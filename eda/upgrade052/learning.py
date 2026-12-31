"""Original bounded regression, classification and optimization engines.

The models train on supplied data only, with group-separated holdout. Outputs
include replayable tree or dual optimization certificates. Synthetic examples
are not calibrated EDA predictive performance claims.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import csr_matrix
from ..spec import require,result,positive,nonnegative

def _data(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    X=np.asarray(x,float);Y=np.asarray(y,float);G=np.asarray(groups)
    require(X.ndim==2 and Y.ndim==G.ndim==1 and len(X)==len(Y)==len(G) and 4<=len(X)<=5000 and 1<=X.shape[1]<=100,'Training shape/budget')
    tr=G!=heldout;te=~tr;require(tr.sum()>=3 and te.sum()>=2 and len(set(G[tr]))>=2,'Two training groups and held-out group required')
    Q=np.asarray(predict,float);require(Q.ndim==2 and 1<=len(Q)<=5000 and Q.shape[1]==X.shape[1],'Prediction feature mismatch')
    return X,Y,G,tr,te,Q

def _normalize_target(y: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    base=float(np.mean(y.astype(np.longdouble)));z=y.astype(np.longdouble)-np.longdouble(base);scale=float(np.max(abs(z))) or 1.
    return np.asarray(z/scale,float),base,scale

def _metrics(actual: '_EDAAny',pred: '_EDAAny',predict: '_EDAAny',tr: '_EDAAny',te: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    error=actual.astype(np.longdouble)-pred.astype(np.longdouble);center=actual.astype(np.longdouble).mean();den=np.sum((actual.astype(np.longdouble)-center)**2);sse=np.sum(error**2)
    return dict(first_prediction=float(predict[0]),heldout_mae=float(np.mean(abs(error))),heldout_r2=float(1-sse/den) if den else float(sse==0),train_count=int(tr.sum()),test_count=int(te.sum()))

def _evaluate(node: '_EDAAny',X: '_EDAAny') -> '_EDAAny':
    if 'leaf' in node:return np.full(len(X),node['leaf'])
    mask=X[:,node['feature']]<=node['threshold'];out=np.empty(len(X))
    if mask.any():out[mask]=_evaluate(node['left'],X[mask])
    if (~mask).any():out[~mask]=_evaluate(node['right'],X[~mask])
    return out

def _threshold(x: '_EDAAny',y: '_EDAAny') -> 'float':
    mid=float(np.longdouble(x)+(np.longdouble(y)-x)/2)
    return float(x) if mid>=y else mid

def _tree(X: '_EDAAny',Y: '_EDAAny',ids: '_EDAAny',depth: '_EDAAny',max_depth: '_EDAAny',rng: '_EDAAny',subspace: '_EDAAny',counter: '_EDAAny',min_child: 'int'=1,reg: 'float'=0.,gamma: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    counter[0]+=1;require(counter[0]<=250000,'Tree node budget exhausted')
    N=len(ids);g=Y[ids];G=float(g.sum());leaf=G/(N+reg)
    if depth>=max_depth or N<2*min_child or np.max(g)==np.min(g):return dict(leaf=leaf,count=N)
    best=None;best_gain=0.
    features=np.sort(rng.choice(X.shape[1],size=subspace,replace=False)) if subspace<X.shape[1] else range(X.shape[1])
    parent=G*G/(N+reg)
    for f in features:
        si=ids[np.argsort(X[ids,f],kind='stable')];v=X[si,f];j=np.arange(min_child,N-min_child+1);valid=v[j-1]<v[j];j=j[valid]
        if not len(j):continue
        prefix=np.cumsum(Y[si]);L=prefix[j-1];R=G-L
        gains=.5*(L*L/(j+reg)+R*R/(N-j+reg)-parent)-gamma;at=int(np.argmax(gains));gain=float(gains[at]);k=int(j[at])
        if gain>best_gain+1e-15:best_gain=gain;best=(int(f),_threshold(v[k-1],v[k]),si[:k],si[k:])
    if best is None:return dict(leaf=leaf,count=N)
    f,t,L,R=best
    return dict(feature=f,threshold=t,gain=best_gain,count=N,left=_tree(X,Y,L,depth+1,max_depth,rng,subspace,counter,min_child,reg,gamma),right=_tree(X,Y,R,depth+1,max_depth,rng,subspace,counter,min_child,reg,gamma))

def _regression_result(Y: '_EDAAny',G: '_EDAAny',tr: '_EDAAny',te: '_EDAAny',actual: '_EDAAny',pred: '_EDAAny',card: '_EDAAny',**extra: '_EDAAny') -> 'dict[str, _EDAAny]':
    return result(_metrics(Y[te],actual,pred,tr,te),series=dict(actual=Y[te],predicted=actual),predictions=pred,provenance=dict(training_groups=sorted(set(G[tr])),heldout_group=str(G[te][0]),validation='group holdout; no calibrated process performance claim'),model_card=card,**extra)

def forest(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',trees: '_EDAAny',seed: '_EDAAny') -> '_EDAAny':
    require(1<=trees<=200 and 0<=seed<=2**32-1,'Tree/seed limit')
    X,Y,G,tr,te,Q=_data(x,y,groups,heldout,predict);A=X[tr];z,base,scale=_normalize_target(Y[tr]);N=len(A);seeds=np.random.default_rng(seed).integers(0,2**32,size=trees,dtype=np.uint64)
    forest=[];train_sum=np.zeros(N);train_count=np.zeros(N,int);test=[];pred=[];counter=[0]
    for ss in seeds:
        rng=np.random.default_rng(int(ss));ids=rng.integers(N,size=N)
        node=_tree(A,z,ids,0,12,rng,max(1,int(math.sqrt(A.shape[1]))),counter)
        forest.append(node);test.append(_evaluate(node,X[te]));pred.append(_evaluate(node,Q));held=np.flatnonzero(np.bincount(ids,minlength=N)==0)
        if len(held):train_sum[held]+=_evaluate(node,A[held]);train_count[held]+=1
    test=np.asarray(test);pred=np.asarray(pred);mean_test=base+scale*test.mean(axis=0);mean_pred=base+scale*pred.mean(axis=0);oob=[float(base+scale*train_sum[i]/train_count[i]) if train_count[i] else None for i in range(N)]
    card=dict(algorithm='original_bootstrap_random_subspace_CART',base_score=base,target_scale=scale,tree_seeds=[int(v) for v in seeds],trees=forest,feature_count=A.shape[1])
    return _regression_result(Y,G,tr,te,mean_test,mean_pred,card,prediction_std=scale*pred.std(axis=0),oob_predictions=oob,oob_counts=train_count)

def boost(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',trees: '_EDAAny',seed: '_EDAAny') -> '_EDAAny':
    require(1<=trees<=200 and 0<=seed<=2**32-1,'Tree/seed limit')
    X,Y,G,tr,te,Q=_data(x,y,groups,heldout,predict);A=X[tr];z,base,scale=_normalize_target(Y[tr]);pred=np.zeros(len(A));held=np.zeros(int(te.sum()));query=np.zeros(len(Q));forest=[];loss=[];counter=[0];rng=np.random.default_rng(seed)
    for _ in range(trees):
        node=_tree(A,z-pred,np.arange(len(A)),0,3,rng,A.shape[1],counter);forest.append(node)
        pred+=.1*_evaluate(node,A);held+=.1*_evaluate(node,X[te]);query+=.1*_evaluate(node,Q);loss.append(float(np.linalg.norm(z-pred)/math.sqrt(len(A))*scale))
    card=dict(algorithm='original_squared_loss_residual_CART_boosting',base_score=base,target_scale=scale,learning_rate=.1,trees=forest)
    return _regression_result(Y,G,tr,te,base+scale*held,base+scale*query,card,training_rmse_history=loss)

def gradient_trees(x: '_EDAAny',y: '_EDAAny',query: '_EDAAny',trees: '_EDAAny',max_depth: '_EDAAny',learning_rate: '_EDAAny',reg_lambda: '_EDAAny',gamma: '_EDAAny',min_child: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,float);Y=np.asarray(y,float);Q=np.asarray(query,float)
    require(X.ndim==Q.ndim==2 and Y.shape==(len(X),) and 2<=len(X)<=2000 and 1<=X.shape[1]<=32 and Q.shape[1]==X.shape[1] and 1<=len(Q)<=2000,'Matrix shape/budget')
    require(1<=trees<=100 and 1<=max_depth<=6 and 1<=min_child<=len(X) and 0<learning_rate<=1,'Boosting controls');nonnegative(reg_lambda=reg_lambda,gamma=gamma)
    z,base,scale=_normalize_target(Y);pr=np.zeros(len(X));qu=np.zeros(len(Q));forest=[];hist=[];counter=[0];G=float(np.longdouble(gamma)/np.longdouble(scale)**2);rng=np.random.default_rng(0)
    # Vectorized split gains, exact threshold placement between adjacent
    # representable coordinates and scaled target gradients.
    for _ in range(trees):
        node=_tree(X,z-pr,np.arange(len(X)),0,max_depth,rng,X.shape[1],counter,min_child,reg_lambda,G);forest.append(node);pr+=learning_rate*_evaluate(node,X);qu+=learning_rate*_evaluate(node,Q);hist.append(float(np.linalg.norm(z-pr)/math.sqrt(len(X))*scale))
    card=dict(algorithm='original_scaled_second_order_tree_boosting',base_score=base,target_scale=scale,learning_rate=learning_rate,reg_lambda=reg_lambda,gamma=gamma,trees=forest)
    return result(dict(train_rmse=hist[-1],trees=len(forest),baseline_rmse=float(np.linalg.norm(z)/math.sqrt(len(X))*scale)),predictions=base+scale*qu,model_card=card,training_rmse_history=hist)

def _rbf(X: '_EDAAny',Y: '_EDAAny',gamma: '_EDAAny') -> '_EDAAny':
    # Blockwise distances keep the temporary tensor small.
    out=np.empty((len(X),len(Y)))
    for i in range(0,len(X),128):
        z=X[i:i+128];dist=np.maximum(0.,np.sum(z*z,axis=1)[:,None]+np.sum(Y*Y,axis=1)[None,:]-2*z@Y.T);out[i:i+128]=np.exp(-gamma*dist)
    return out

def _project_l1(w: '_EDAAny',step_eps: '_EDAAny',C: '_EDAAny') -> '_EDAAny':
    # Prox of epsilon|beta| + box constraint with exact sum-zero constraint,
    # solved by monotone scalar multiplier bisection.
    lo=float(w.min()-step_eps-C);hi=float(w.max()+step_eps+C)
    for _ in range(65):
        mid=(lo+hi)/2;q=w-mid;x=np.clip(np.sign(q)*np.maximum(abs(q)-step_eps,0.),-C,C);s=x.sum()
        if s>0:lo=mid
        else:hi=mid
    q=w-(lo+hi)/2
    return np.clip(np.sign(q)*np.maximum(abs(q)-step_eps,0.),-C,C)

def _bias_and_gap(K: '_EDAAny',z: '_EDAAny',beta: '_EDAAny',C: '_EDAAny',eps: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    raw=K@beta;v=z-raw;tol=max(1e-11,1e-7*max(C,1e-12));zero=abs(beta)<=tol;pos=(beta>tol)&(beta<C-tol);neg=(beta<-tol)&(beta>-C+tol)
    lows=list(v[zero]-eps)+list(v[pos]-eps)+list(v[neg]+eps)+list(v[(beta<=-C+tol)&~zero]+eps)
    highs=list(v[zero]+eps)+list(v[pos]-eps)+list(v[neg]+eps)+list(v[(beta>=C-tol)&~zero]-eps)
    low=max(lows) if lows else -math.inf;high=min(highs) if highs else math.inf
    bias=(low+high)/2 if math.isfinite(low) and math.isfinite(high) else low if math.isfinite(low) else high if math.isfinite(high) else float(np.median(v))
    norm=float(beta@raw);primal=.5*norm+C*float(np.maximum(0,abs(z-raw-bias)-eps).sum());dual=float(z@beta)-eps*float(abs(beta).sum())-.5*norm
    return bias,primal,dual

def svr(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',c: '_EDAAny',epsilon: '_EDAAny') -> '_EDAAny':
    positive(c=c);nonnegative(epsilon=epsilon)
    X,Y,G,tr,te,Q=_data(x,y,groups,heldout,predict);A=X[tr];center=np.asarray(A.astype(np.longdouble).mean(axis=0),float);raw=A.astype(np.longdouble)-center.astype(np.longdouble);std=np.asarray(np.sqrt(np.mean(raw*raw,axis=0)),float);std=np.where(std>0,std,1.);Z=np.asarray(raw/std.astype(np.longdouble),float)
    transform=lambda v:np.asarray((v.astype(np.longdouble)-center.astype(np.longdouble))/std.astype(np.longdouble),float)
    var=float(np.var(Z));gamma=1/(Z.shape[1]*var) if var else 1.;base=float(Y[tr].astype(np.longdouble).mean());r=Y[tr].astype(np.longdouble)-np.longdouble(base);scale=max(float(np.max(abs(r))),float(c),float(epsilon),np.finfo(float).tiny)
    z=np.asarray(r/scale,float);C=c/scale;eps=epsilon/scale;N=len(Z)
    if np.max(z)-np.min(z)<=2*eps:
        # Zero dual is globally optimal whenever a single common intercept
        # lies inside every epsilon tube; avoid building an unnecessary K.
        bias=(float(z.min())+float(z.max()))/2;beta=np.zeros(N);primal=dual=0.;iters=0
    else:
        K=_rbf(Z,Z,gamma);L=float(np.max(K.sum(axis=1)));step=1/max(L,1e-12);beta=np.zeros(N);acc=beta.copy();t=1.
        for iters in range(1,5001):
            new=_project_l1(acc-step*(K@acc-z),step*eps,C);tn=(1+math.sqrt(1+4*t*t))/2;acc=new+(t-1)/tn*(new-beta);beta=new;t=tn
            if iters%25==0 or iters==5000:
                bias,primal,dual=_bias_and_gap(K,z,beta,C,eps)
                if primal-dual<=1e-7*max(1.,abs(primal),abs(dual)):break
        require(primal-dual<=1e-5*max(1.,abs(primal),abs(dual)),'SVR dual optimization convergence budget')
    support=np.flatnonzero(beta!=0)
    def predict0(U: '_EDAAny') -> '_EDAAny':
        return base+scale*(bias+(_rbf(transform(U),Z[support],gamma)@beta[support] if len(support) else np.zeros(len(U))))
    card=dict(algorithm='original_projected_proximal_epsilon_SVR',feature_center=center,feature_scale=std,gamma=gamma,target_base=base,target_scale=scale,normalized_bias=bias,dual=beta,support_indices=support,C_normalized=C,epsilon_normalized=eps,primal=primal,dual_objective=dual,iterations=iters)
    return _regression_result(Y,G,tr,te,predict0(X[te]),predict0(Q),card,normalized_duality_gap=max(0.,primal-dual))

def gnn(features: '_EDAAny',edges_spec: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(features,float);W=np.asarray(weights,float);require(X.ndim==W.ndim==2 and 1<=len(X)<=1000 and X.shape[1]==W.shape[0]<=100 and all(len(e)==2 and all(type(i)is int and 0<=i<len(X) for i in e) for e in edges_spec),'Graph tensors')
    edges={(u,v) for u,v in edges_spec}|{(v,u) for u,v in edges_spec};N=len(X)
    if edges:
        u,v=zip(*edges);A=csr_matrix((np.ones(len(u)),(u,v)),shape=(N,N));degree=np.diff(A.indptr);msg=A@X/np.maximum(degree[:,None],1)
    else:degree=np.zeros(N,int);msg=np.zeros_like(X)
    before=(X+msg)@W;Z=np.maximum(0,before)
    return result(dict(first_embedding=Z[0,0]),embedding=Z,neighbor_degree=degree,mean_neighbor_message=msg,preactivation=before,relu_active=before>0)

@__import__("functools").lru_cache(maxsize=256)
def _c(n: '_EDAAny') -> '_EDAAny':
    if n<=1:return 0.
    return 2*sum(1/i for i in range(1,n))-2*(n-1)/n

def isolation(x: '_EDAAny',contamination: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,float);require(X.ndim==2 and 5<=len(X)<=5000 and 1<=X.shape[1]<=100 and 0<contamination<=.5 and 0<=seed<=2**32-1,'Anomaly input limit')
    N,D=X.shape;psi=min(256,N);depth=math.ceil(math.log2(psi));seeds=np.random.default_rng(seed).integers(0,2**32,size=100,dtype=np.uint64);trees=[];paths=np.zeros(N)
    def build(ids: '_EDAAny',level: '_EDAAny',rng: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
        lo=X[ids].min(axis=0);hi=X[ids].max(axis=0);features=np.flatnonzero(lo<hi)
        if len(ids)<=1 or level>=depth or len(features)==0:return dict(size=len(ids))
        k=int(rng.choice(features));u=rng.random();cut=float(np.longdouble(lo[k])+(np.longdouble(hi[k])-lo[k])*u)
        if cut>=hi[k]:cut=float(lo[k])
        mask=X[ids,k]<=cut
        if not mask.any() or mask.all():return dict(size=len(ids))
        return dict(feature=k,threshold=cut,left=build(ids[mask],level+1,rng),right=build(ids[~mask],level+1,rng))
    def walk(t: '_EDAAny',A: '_EDAAny',level: 'int'=0) -> '_EDAAny':
        if 'size' in t:return np.full(len(A),level+_c(t['size']))
        mask=A[:,t['feature']]<=t['threshold'];v=np.empty(len(A))
        if mask.any():v[mask]=walk(t['left'],A[mask],level+1)
        if (~mask).any():v[~mask]=walk(t['right'],A[~mask],level+1)
        return v
    for ss in seeds:
        rng=np.random.default_rng(int(ss));ids=rng.choice(N,size=psi,replace=False);tree=build(ids,0,rng);trees.append(tree);paths+=walk(tree,X)
    mean=paths/100.;anomaly=np.exp2(-mean/_c(psi));threshold=float(np.quantile(anomaly,1-contamination));labels=np.where(anomaly>threshold,-1,1)
    return result(dict(anomalies=int((labels==-1).sum())),labels=labels,scores=threshold-anomaly,anomaly_scores=anomaly,mean_isolation_depth=mean,threshold=threshold,model_card=dict(algorithm='original_random_axis_isolation_forest',subsample_size=psi,max_depth=depth,tree_seeds=[int(s) for s in seeds],trees=trees))
