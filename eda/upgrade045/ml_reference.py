"""Group-isolated numerical references, synthetic PDE and exact ranking checks."""
from typing import Any as _EDAAny
import math
import numpy as np
from sklearn.linear_model import LinearRegression,Ridge,Lasso,ElasticNet
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF
from sklearn.metrics import r2_score
from scipy.special import ndtr
from . import ml as k
from ..ml import REG
def huge() -> 'dict[_EDAAny, _EDAAny]':
    return dict(x=[[i*1e149] for i in range(6)],y=[1.,3.,5.,7.,9.,11.],groups=['a','a','b','b','c','c'],heldout='c',predict=[[6e149]])
D={
'D19-F01':(k.linear,huge(),'Centered scale-conditioned SVD least squares'),
'D19-F02':(k.ridge,huge(),'Spectral ridge with normalized regularization'),
'D19-F03':(k.lasso,huge(),'Feature-scaled coordinate descent with KKT termination'),
'D19-F04':(k.elastic,huge(),'Feature-scaled elastic-net coordinate descent'),
'D19-F05':(k.gp,dict(x=[[i/10.] for i in range(150)],y=[math.sin(i/10.) for i in range(150)],groups=['a']*50+['b']*50+['c']*50,heldout='c',predict=[[.5],[2.5]]),'Cholesky fixed-kernel group holdout GP'),
'D19-F11':(k.gnn,dict(features=[[((i+j)%7)/7. for j in range(100)] for i in range(1000)],edges_spec=[[i,i+1] for i in range(999)],weights=[[.01]]*100),'Sparse deduplicated graph aggregation'),
'D19-F12':(k.conv,dict(samples=24,size=64,seed=42),'Streaming square-root convolution regression'),
'D19-F13':(k.pinn,dict(nodes=80,hidden=4,seed=7),'Boundary-conforming enriched neural trial basis'),
'D19-F14':(k.autoencoder,dict(samples=10000,seed=13,latent=2),'Tall-skinny covariance eigensolve'),
'D19-F15':(k.pca,dict(x=[[0.,0.],[1e-200,1e-200],[2e-200,2e-200],[3e-200,3e-200]],components=1),'Scale-conditioned principal component decomposition'),
'D19-F18':(k.bayes,dict(grid=[i/10. for i in range(100)],target=3.4,iterations=50,length_scale=1.),'Incremental Cholesky posterior Bayesian selection'),
'D19-F22':(k.nsga,dict(objectives=[[float(i),float(i)] for i in range(120)],keep=60),'Dominance graph topological nondominated ranking'),
}
def close(a: '_EDAAny',b: '_EDAAny',rtol: 'float'=1e-7,atol: 'float'=1e-9) -> '_EDAAny':return np.asarray(a).shape==np.asarray(b).shape and bool(np.allclose(a,b,rtol=rtol,atol=atol))
def certify(fid: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> '_EDAAny':
    m=o['metrics']
    if fid in ('D19-F01','D19-F02','D19-F03','D19-F04','D19-F05'):
        X=np.asarray(p['x'],float);Y=np.asarray(p['y'],float);G=np.asarray(p['groups']);P=np.asarray(p['predict']);tr=G!=p['heldout'];te=~tr;A=X[tr];b=Y[tr]
        if m['train_count']!=tr.sum() or m['test_count']!=te.sum() or o['provenance']['training_groups']!=sorted(set(G[tr])) or o['provenance']['heldout_group']!=p['heldout'] or not close(o['series']['actual'],Y[te]):return False
        if fid=='D19-F05':
            estimator=GaussianProcessRegressor(kernel=RBF(p['length_scale'],length_scale_bounds='fixed'),alpha=1e-8,normalize_y=True,optimizer=None).fit(A,b)
            ref=estimator.predict(P);test=estimator.predict(X[te])
        elif A.shape[1]==1:
            # Independent 1D analytic covariance and soft-threshold normal equation.
            a=A[:,0].astype(np.longdouble);bb=b.astype(np.longdouble);x0=a.mean();y0=bb.mean();a=a-x0;bb=bb-y0;dot=a@bb;ss=a@a
            alpha=np.longdouble(p.get('alpha',0.));n=len(a)
            if fid=='D19-F01':coef=dot/ss if ss else 0.
            elif fid=='D19-F02':coef=dot/(ss+alpha)
            else:
                ratio=np.longdouble(p.get('l1_ratio',1.));coef=np.sign(dot)*max(np.longdouble(0),abs(dot)-n*alpha*ratio)/(ss+n*alpha*(1-ratio)) if ss else 0.
            ref=np.asarray(y0+(P[:,0].astype(np.longdouble)-x0)*coef,float);test=np.asarray(y0+(X[te,0].astype(np.longdouble)-x0)*coef,float)
        else:
            if fid=='D19-F01':model=LinearRegression()
            elif fid=='D19-F02':model=Ridge(alpha=p['alpha'])
            elif fid=='D19-F03':model=Lasso(alpha=p['alpha'],tol=1e-11,max_iter=10000)
            else:model=ElasticNet(alpha=p['alpha'],l1_ratio=p['l1_ratio'],tol=1e-11,max_iter=10000)
            model.fit(A,b);ref=model.predict(P);test=model.predict(X[te])
        if not close(o['predictions'],ref,rtol=1e-5,atol=1e-7) or not close(o['series']['predicted'],test,rtol=1e-5,atol=1e-7):return False
        actual=np.asarray(o['series']['predicted']);mae=np.mean(abs(actual-Y[te]));r2=r2_score(Y[te],actual,force_finite=True)
        return math.isclose(m['heldout_mae'],mae,rel_tol=1e-6,abs_tol=1e-8) and math.isclose(m['heldout_r2'],r2,rel_tol=1e-6,abs_tol=1e-8) and math.isclose(m['first_prediction'],o['predictions'][0],rel_tol=1e-12,abs_tol=1e-10)
    if fid=='D19-F11':
        X=np.asarray(p['features']);W=np.asarray(p['weights']);adj=[set() for _ in X]
        for a,b in p['edges_spec']:adj[a].add(b);adj[b].add(a)
        ref=np.maximum(0,np.asarray([X[i]+X[list(t)].mean(0) if t else X[i] for i,t in enumerate(adj)])@W)
        return close(o['embedding'],ref) and m['first_embedding']==o['embedding'][0][0]
    if fid=='D19-F12':
        fit=np.asarray(o['kernel']);w=np.array([[0.,.1,0.],[.1,.6,.1],[0.,.1,0.]])
        # Independent convolution on each held-out image, with original seeded maps.
        from scipy.signal import convolve2d
        rng=np.random.default_rng(p['seed']);X=rng.uniform(0,1,(p['samples'],p['size'],p['size']));test=X[int(.8*len(X)):];e=[]
        for a in test:e.append(np.mean((convolve2d(a,fit[::-1,::-1],mode='same')-convolve2d(a,w,mode='same'))**2))
        err=float(np.mean(e));return close(fit,w,rtol=1e-7,atol=1e-8) and math.isclose(m['test_mse'],err,abs_tol=1e-12) and m['test_mse_lt_1e_10']==(err<1e-10) and m['heldout_maps']==len(test)
    if fid=='D19-F13':
        x=np.asarray(o['series']['x']);y=np.asarray(o['series']['predicted']);ref=x*(1-x);err=np.max(abs(y-ref));r=(y[2:]-2*y[1:-1]+y[:-2])/(x[1]-x[0])**2+2
        return len(x)==len(y)==101 and x[0]==0 and x[-1]==1 and y[0]==0 and y[-1]==0 and math.isclose(m['max_error'],err,abs_tol=1e-12) and m['max_error_lt_01'] and err<1e-5 and np.sqrt(np.mean(r*r))<1e-3 and m['residual_rms']<1e-3
    if fid=='D19-F14':
        rng=np.random.default_rng(p['seed']);X=rng.normal(size=(p['samples'],2))@np.array([[1.,2.,3.,4.],[2.,-1.,1.,0.]]);n=int(.8*len(X));mean=X[:n].mean(0);_,_,V=np.linalg.svd(X[:n]-mean,full_matrices=False);W=V[:p['latent']].T;ref=(X[n:]-mean)@W@W.T+mean;err=np.mean((ref-X[n:])**2)
        return close(o['reconstructed'],ref[:50]) and math.isclose(m['test_mse'],err,rel_tol=1e-7,abs_tol=1e-12) and m['test_mse_lt_1e_10']==(err<1e-10)
    if fid=='D19-F15':
        X=np.asarray(p['x']);scale=max(float(np.max(abs(X))),np.finfo(float).tiny);A=X/scale;A-=A.mean(0);C=A.T@A;w,V=np.linalg.eigh(C);v=np.asarray(o['components']);T=np.asarray(o['transformed'])/scale;d=p['components']
        return close(v@v.T,np.eye(d)) and close(A@v.T,T) and math.isclose(m['explained_fraction'],float(w[-d:].sum()/w.sum()),rel_tol=1e-7) and close(np.sum(T*T,axis=0),w[::-1][:d],rtol=1e-7)
    if fid=='D19-F18':
        X=np.asarray(p['grid']).reshape(-1,1);seen=[0,len(X)-1];values=(X[:,0]-p['target'])**2
        if len(o['history'])!=p['iterations']-2:return False
        for row in o['history']:
            left=[i for i in range(len(X)) if i not in seen];y=values[seen];gp=GaussianProcessRegressor(kernel=RBF(p['length_scale'],length_scale_bounds='fixed'),normalize_y=True,optimizer=None,alpha=1e-8).fit(X[seen],y)
            mu,sig=gp.predict(X[left],return_std=True);gap=min(y)-mu;z=np.divide(gap,sig,out=np.zeros_like(gap),where=sig>0)
            acq=np.where(sig>0,np.maximum(0,gap*ndtr(z)+sig*np.exp(-z*z/2)/math.sqrt(2*math.pi)),np.maximum(gap,0));j=row['index']
            if j not in left or row['x']!=p['grid'][j] or not math.isclose(row['objective'],values[j],rel_tol=1e-8,abs_tol=1e-10) or not math.isclose(float(acq[left.index(j)]),float(max(acq)),rel_tol=1e-5,abs_tol=1e-8) or not math.isclose(row['acquisition'],float(max(acq)),rel_tol=1e-5,abs_tol=1e-8):return False
            seen.append(j)
        j=min(seen,key=lambda i:values[i]);return m['evaluations']==len(seen) and m['best_x']==p['grid'][j] and math.isclose(m['best_objective'],values[j],rel_tol=1e-8,abs_tol=1e-10)
    if fid=='D19-F22':
        X=np.asarray(p['objectives']);rem=list(range(len(X)));fronts=[];sel=[]
        while rem:
            q=[i for i in rem if not np.any(np.all(X[rem]<=X[i],axis=1)&np.any(X[rem]<X[i],axis=1))];fronts.append(q);s=set(q);rem=[i for i in rem if i not in s]
        if o['fronts']!=fronts or m['first_front']!=len(fronts[0]):return False
        for q in fronts:
            if len(sel)+len(q)<=p['keep']:sel.extend(q);continue
            d=np.zeros(len(X))
            for k in range(X.shape[1]):
                s=sorted(q,key=lambda i:(X[i,k],i));d[s[0]]=d[s[-1]]=math.inf;span=X[s[-1],k]-X[s[0],k]
                if span>0:
                    for a,b,c in zip(s,s[1:],s[2:]):d[b]+=(X[c,k]-X[a,k])/span
            sel.extend(sorted(q,key=lambda i:(-d[i],i))[:p['keep']-len(sel)]);break
        return o['selected']==sel
    raise KeyError(fid)
