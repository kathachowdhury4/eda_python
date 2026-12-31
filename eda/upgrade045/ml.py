"""Bounded group-isolated surrogate fitting, sparse message passing and optimizer kernels."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import cho_factor,cho_solve,solve_triangular
from scipy.sparse import coo_matrix
from scipy.spatial.distance import cdist
from scipy.special import ndtr
from ..spec import result,require,positive

def _split(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    X=np.asarray(x,float);Y=np.asarray(y,float);G=np.asarray(groups);P=np.asarray(predict,float)
    require(X.ndim==2 and Y.ndim==G.ndim==1 and len(X)==len(Y)==len(G) and 4<=len(X)<=5000 and 1<=X.shape[1]<=100,'training shape')
    tr=G!=heldout;te=~tr;require(tr.sum()>=3 and te.sum()>=2 and len(set(G[tr]))>=2,'group holdout')
    require(P.ndim==2 and 1<=len(P)<=5000 and P.shape[1]==X.shape[1],'prediction shape')
    return X,Y,G,P,tr,te
def _out(Y: '_EDAAny',G: '_EDAAny',tr: '_EDAAny',te: '_EDAAny',heldout: '_EDAAny',test: '_EDAAny',p: '_EDAAny',extra: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    y=Y[te];scale=max(float(np.max(abs(y))),float(np.max(abs(test))),np.finfo(float).tiny)
    e=(test/scale-y/scale);mae=np.mean(abs(e))*scale;z=y/scale;den=np.sum((z-z.mean())**2);num=np.sum(e*e);r2=1.-num/den if den else float(num==0)
    return result(dict(first_prediction=p[0],heldout_mae=mae,heldout_r2=r2,train_count=int(tr.sum()),test_count=int(te.sum())),series=dict(actual=y,predicted=test),predictions=p,provenance=dict(training_groups=sorted(set(G[tr])),heldout_group=heldout,validation='group holdout; synthetic fixture, not representative process data'),**(extra or {}))
def _linear(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: '_EDAAny'=None) -> '_EDAAny':
    X,Y,G,P,tr,te=_split(x,y,groups,heldout,predict);A=X[tr];b=Y[tr]
    sx=max(float(np.max(abs(A))),np.finfo(float).tiny);sy=max(float(np.max(abs(b))),np.finfo(float).tiny);A=A/sx;b=b/sy
    xm=A.mean(0);ym=b.mean();A-=xm;b-=ym
    U,s,V=np.linalg.svd(A,full_matrices=False)
    if alpha is None:
        keep=s>max(A.shape)*np.finfo(float).eps*s[0];w=np.zeros_like(s);w[keep]=1/s[keep]
    else:
        lam=np.longdouble(alpha)/np.longdouble(sx)**2
        w=np.asarray(np.divide(s.astype(np.longdouble),s.astype(np.longdouble)**2+lam,where=(s.astype(np.longdouble)**2+lam)>0,out=np.zeros_like(s,dtype=np.longdouble)),float)
    beta=V.T@(w*(U.T@b))
    def pred(q: '_EDAAny') -> '_EDAAny':return np.asarray(((q.astype(np.longdouble)/sx-xm)@beta+ym)*sy,float)
    return _out(Y,G,tr,te,heldout,pred(X[te]),pred(P),dict(normalized_coefficients=beta,feature_scale=sx,target_scale=sy,feature_center=xm,target_center=ym))
def linear(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny') -> '_EDAAny':return _linear(x,y,groups,heldout,predict)
def ridge(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: '_EDAAny') -> '_EDAAny':positive(alpha=alpha);return _linear(x,y,groups,heldout,predict,alpha)

def _coordinate(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: '_EDAAny',l1_ratio: '_EDAAny') -> '_EDAAny':
    positive(alpha=alpha);require(0<l1_ratio<=1,'elastic ratio')
    X,Y,G,P,tr,te=_split(x,y,groups,heldout,predict);A=X[tr];b=Y[tr];sx=np.maximum(np.max(abs(A),axis=0),np.finfo(float).tiny);sy=max(float(np.max(abs(b))),np.finfo(float).tiny)
    A=A/sx;b=b/sy;xm=A.mean(0);ym=b.mean();A-=xm;b-=ym;n,f=A.shape
    l1=np.longdouble(alpha)*l1_ratio/(sx.astype(np.longdouble)*sy);l2=np.longdouble(alpha)*(1-l1_ratio)/(sx.astype(np.longdouble)**2)
    diag=np.sum(A*A,axis=0)/n;coef=np.zeros(f);r=b.copy();kkt=math.inf
    for _ in range(10000):
        for j in range(f):
            z=coef[j];r+=A[:,j]*z;corr=float(A[:,j]@r/n);den=np.longdouble(diag[j])+l2[j]
            coef[j]=float(np.sign(corr)*max(np.longdouble(0),abs(np.longdouble(corr))-l1[j])/den) if den>0 else 0.
            r-=A[:,j]*coef[j]
        grad=-(A.T@r)/n+l2*coef;err=np.where(coef!=0,abs(grad+l1*np.sign(coef)),np.maximum(0,abs(grad)-l1))
        kkt=float(np.max(err))
        if kkt<1e-10:break
    else:raise ValueError('coordinate descent KKT convergence budget')
    def pred(q: '_EDAAny') -> '_EDAAny':return np.asarray(((q.astype(np.longdouble)/sx-xm)@coef+ym)*sy,float)
    return _out(Y,G,tr,te,heldout,pred(X[te]),pred(P),dict(normalized_coefficients=coef,feature_scale=sx,target_scale=sy,feature_center=xm,target_center=ym,kkt_residual=kkt))
def lasso(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: '_EDAAny') -> '_EDAAny':return _coordinate(x,y,groups,heldout,predict,alpha,1.)
def elastic(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',alpha: '_EDAAny',l1_ratio: '_EDAAny') -> '_EDAAny':return _coordinate(x,y,groups,heldout,predict,alpha,l1_ratio)

def _rbf(A: '_EDAAny',B: '_EDAAny',length: '_EDAAny') -> '_EDAAny':
    # Center all differences in a common coordinate system and avoid norm overflow.
    with np.errstate(over='ignore',invalid='ignore'):
        D=cdist(A/length,B/length,metric='sqeuclidean')
    # Extremely wide values can overflow before subtracting nearly equal entries.
    if not np.all(np.isfinite(D)):
        D=np.empty((len(A),len(B)))
        for i,a in enumerate(A):D[i]=np.asarray(np.sum(((B.astype(np.longdouble)-a)/np.longdouble(length))**2,axis=1),float)
    return np.exp(-.5*D)
def gp(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',length_scale: '_EDAAny') -> '_EDAAny':
    positive(length_scale=length_scale);X,Y,G,P,tr,te=_split(x,y,groups,heldout,predict);A=X[tr];b=Y[tr]
    scale=max(float(np.max(abs(b))),np.finfo(float).tiny);z=b/scale;mean=z.mean();std=z.std();std=std if std else 1.
    K=_rbf(A,A,length_scale);K.flat[::len(K)+1]+=1e-8;C=cho_factor(K,lower=True);coef=cho_solve(C,(z-mean)/std)
    def pred(q: '_EDAAny') -> '_EDAAny':return (_rbf(q,A,length_scale)@coef*std+mean)*scale
    return _out(Y,G,tr,te,heldout,pred(X[te]),pred(P))

def gnn(features: '_EDAAny',edges_spec: '_EDAAny',weights: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(features,float);W=np.asarray(weights,float);require(X.ndim==W.ndim==2 and 1<=len(X)<=1000 and X.shape[1]==W.shape[0]<=100 and all(len(e)==2 and all(type(i)is int and 0<=i<len(X) for i in e) for e in edges_spec),'graph tensors')
    ed={(a,b) for a,b in edges_spec}|{(b,a) for a,b in edges_spec};n=len(X)
    row,col=zip(*ed) if ed else ([],[]);A=coo_matrix((np.ones(len(ed)),(row,col)),shape=(n,n)).tocsr();degree=np.asarray(A.sum(axis=1)).ravel();message=A@X/np.maximum(degree[:,None],1)
    Y=np.maximum(0,(X+message)@W)
    return result(dict(first_embedding=Y[0,0]),embedding=Y)

def conv(samples: '_EDAAny',size: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(5<=samples<=200 and 4<=size<=64 and samples*size*size<=100000,'training scope')
    rng=np.random.default_rng(seed);X=rng.uniform(0,1,(samples,size,size));w=np.array([0.,.1,0.,.1,.6,.1,0.,.1,0.]);n=int(.8*samples)
    def patch(a: '_EDAAny') -> '_EDAAny':return np.lib.stride_tricks.sliding_window_view(np.pad(a,1),(3,3)).reshape(-1,9)
    # Streaming square-root least squares: QR compressed sufficient factor per map.
    R=np.empty((0,10))
    for a in X[:n]:
        P=patch(a);R=np.linalg.qr(np.vstack((R,np.c_[P,P@w])),mode='r')
    fit=np.linalg.lstsq(R[:,:9],R[:,9],rcond=None)[0];err=0.
    for a in X[n:]:
        P=patch(a);err+=float(np.sum((P@(fit-w))**2))
    err/=((samples-n)*size*size)
    return result(dict(test_mse=err,test_mse_lt_1e_10=err<1e-10,heldout_maps=samples-n),kernel=fit.reshape(3,3))

def pinn(nodes: '_EDAAny',hidden: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(20<=nodes<=2000 and 4<=hidden<=64 and nodes>hidden,'PINN feature bound')
    rng=np.random.default_rng(seed);w=rng.uniform(.5,4,hidden);b=rng.uniform(-2,2,hidden)
    def feat(x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        x=np.asarray(x)[:,None];t=np.tanh(x*w+b);d=(1-t*t)*w;dd=-2*t*(1-t*t)*w*w;g=x*(1-x)
        # Enrich the learned trial basis with a constant mode while enforcing hard BC.
        return np.c_[g,g*t],np.c_[-2*np.ones(len(x)),-2*t+2*(1-2*x)*d+g*dd]
    x=np.linspace(.01,.99,nodes);_,D=feat(x);s=np.linalg.norm(D,axis=0);coef=np.linalg.lstsq(D/s,np.full(nodes,-2.),rcond=1e-10)[0]/s
    z=np.linspace(0,1,101);U,R=feat(z);u=U@coef;ref=z*(1-z);err=float(np.max(abs(u-ref)))
    return result(dict(max_error=err,max_error_lt_01=err<.01,residual_rms=np.sqrt(np.mean((R@coef+2)**2))),series=dict(x=z,predicted=u,reference=ref))

def autoencoder(samples: '_EDAAny',seed: '_EDAAny',latent: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(20<=samples<=10000 and 1<=latent<=4,'data bound')
    rng=np.random.default_rng(seed);X=rng.normal(size=(samples,2))@np.array([[1.,2.,3.,4.],[2.,-1.,1.,0.]]);n=int(.8*samples)
    mean=X[:n].mean(0);A=X[:n]-mean;w,V=np.linalg.eigh(A.T@A);W=V[:,::-1][:,:latent];z=(X[n:]-mean)@W;p=z@W.T+mean;err=np.mean((p-X[n:])**2)
    return result(dict(test_mse=err,test_mse_lt_1e_10=err<1e-10),latent=z[:50],reconstructed=p[:50],basis=W.T)

def pca(x: '_EDAAny',components: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(x,float);require(X.ndim==2 and 2<=len(X)<=5000 and 1<=components<=min(X.shape) and X.shape[1]<=100,'PCA shape')
    scale=max(float(np.max(abs(X))),np.finfo(float).tiny);A=X/scale;A-=A.mean(0);U,s,V=np.linalg.svd(A,full_matrices=False);require(s[0]>0,'constant PCA samples')
    f=(s/s[0])**2;basis=V[:components];T=(A@basis.T)*scale
    return result(dict(explained_fraction=float(np.sum(f[:components])/np.sum(f))),transformed=T,components=basis)

def bayes(grid: '_EDAAny',target: '_EDAAny',iterations: '_EDAAny',length_scale: '_EDAAny') -> 'dict[str, _EDAAny]':
    positive(length_scale=length_scale);require(2<=len(grid)<=200 and len(set(grid))==len(grid) and 2<=iterations<=len(grid),'grid bounds')
    X=np.asarray(grid,float).reshape(-1,1);K=_rbf(X,X,length_scale);values=(X[:,0]-target)**2;seen=[0,len(grid)-1];hist=[];L=np.linalg.cholesky(K[np.ix_(seen,seen)]+1e-8*np.eye(2))
    for _ in range(2,iterations):
        y=values[seen];mean=y.mean();sd=y.std();sd=sd if sd else 1.
        coef=cho_solve((L,True),(y-mean)/sd);left=[j for j in range(len(grid)) if j not in seen];B=K[np.ix_(left,seen)]
        mu=B@coef*sd+mean;V=solve_triangular(L,B.T,lower=True);sigma=np.sqrt(np.maximum(0,1-np.sum(V*V,axis=0)))*sd;gap=min(y)-mu
        z=np.divide(gap,sigma,out=np.zeros_like(gap),where=sigma>0);acq=np.where(sigma>0,np.maximum(0,gap*ndtr(z)+sigma*np.exp(-.5*z*z)/math.sqrt(2*math.pi)),np.maximum(0,gap))
        j=left[int(np.argmax(acq))];v=solve_triangular(L,K[j,seen],lower=True);diag=math.sqrt(max(1e-15,1+1e-8-float(v@v)));N=np.zeros((len(L)+1,len(L)+1));N[:-1,:-1]=L;N[-1,:-1]=v;N[-1,-1]=diag;L=N;seen.append(j);hist.append(dict(index=j,x=grid[j],acquisition=float(max(acq)),objective=float(values[j])))
    best=min(seen,key=lambda j:values[j]);return result(dict(best_x=grid[best],best_objective=values[best],evaluations=len(seen)),history=hist)

def nsga(objectives: '_EDAAny',keep: '_EDAAny') -> 'dict[str, _EDAAny]':
    X=np.asarray(objectives,float);require(X.ndim==2 and 1<=keep<=len(X)<=1000 and 2<=X.shape[1]<=5,'population bounds');n=len(X)
    # O(n²) dominance graph once, then topological stripping of zero indegree nodes.
    dom=np.all(X[:,None,:]<=X[None,:,:],axis=2)&np.any(X[:,None,:]<X[None,:,:],axis=2)
    count=dom.sum(0);fronts=[];remaining=np.ones(n,bool);selected=[]
    while remaining.any():
        q=np.flatnonzero(remaining&(count==0));require(len(q)>0,'dominance cycle');fronts.append(q.tolist());remaining[q]=False;count-=dom[q].sum(0)
    for q in fronts:
        if len(selected)+len(q)<=keep:selected.extend(q);continue
        d={i:0. for i in q}
        for j in range(X.shape[1]):
            order=sorted(q,key=lambda i:(X[i,j],i));d[order[0]]=d[order[-1]]=math.inf;span=X[order[-1],j]-X[order[0],j]
            if span>0:
                for a,b,c in zip(order,order[1:],order[2:]):d[b]+=(X[c,j]-X[a,j])/span
        selected.extend(sorted(q,key=lambda i:(-d[i],i))[:keep-len(selected)]);break
    return result(dict(first_front=len(fronts[0])),fronts=fronts,selected=selected)
