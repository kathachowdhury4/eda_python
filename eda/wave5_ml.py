"""Small reproducible AI/ML reference algorithms, no proprietary training data."""
from typing import Any as _EDAAny
import math
import numpy as np
from sklearn.neural_network import MLPRegressor
from sklearn.preprocessing import StandardScaler
from sklearn.model_selection import train_test_split
from sklearn.metrics import mean_squared_error
from .spec import model,require,positive,result
@model("D19-F10","MLP surrogate training","Deterministic standardized one-dimensional synthetic regression, held-out test split, explicit error, no calibrated EDA data","normalized",dict(samples=100,seed=42,hidden=8,iterations=500),dict(test_rmse_lt_01=True))
def mlp(samples: 'int',seed: 'int',hidden: 'int',iterations: 'int') -> 'dict[str, _EDAAny]':
    require(30<=samples<=10000 and 2<=hidden<=64 and 50<=iterations<=2000,"Training budget")
    rng=np.random.default_rng(seed);X=rng.uniform(-1,1,(samples,1));y=2*X[:,0]+.2;xt,xv,yt,yv=train_test_split(X,y,test_size=.25,random_state=seed);s=StandardScaler().fit(xt);m=MLPRegressor(hidden_layer_sizes=(hidden,),activation="tanh",solver="lbfgs",max_iter=iterations,random_state=seed).fit(s.transform(xt),yt);p=m.predict(s.transform(xv));err=math.sqrt(mean_squared_error(yv,p))
    return result(dict(test_rmse=err,test_rmse_lt_01=err<.1,train_count=len(xt),test_count=len(xv)),predicted=p,actual=yv)
@model("D19-F11","Graph message-passing netlist encoding","Fixed-weight one-layer mean message passing on undirected graph with self-feature residual; no learned weights","normalized",dict(features=[[1.,0.],[0.,1.]],edges_spec=[[0,1]],weights=[[1.,0.],[0.,1.]]),dict(first_embedding=1.))
def gnn(features: 'list[_EDAAny]',edges_spec: 'list[_EDAAny]',weights: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    X=np.array(features,float);W=np.array(weights,float);require(X.ndim==W.ndim==2 and 1<=len(X)<=1000 and X.shape[1]==W.shape[0]<=100 and all(len(e)==2 and all(type(i)is int and 0<=i<len(X) for i in e) for e in edges_spec),"Graph tensors")
    adj=np.zeros((len(X),len(X)))
    for a,b in edges_spec:adj[a,b]=adj[b,a]=1
    degree=adj.sum(1);message=adj@X/np.maximum(degree[:,None],1);Y=np.maximum(0,(X+message)@W)
    return result(dict(first_embedding=Y[0,0]),embedding=Y)
@model("D19-F12","Convolutional congestion surrogate","Train a shared 3x3 linear convolution kernel by least squares on separate seeded synthetic density maps; no full deep CNN or physical label calibration","normalized",dict(samples=20,size=8,seed=42),dict(test_mse_lt_1e_10=True))
def conv(samples: 'int',size: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(5<=samples<=200 and 4<=size<=64 and samples*size*size<=100000,"Training scope")
    rng=np.random.default_rng(seed);X=rng.uniform(0,1,(samples,size,size));p=np.lib.stride_tricks.sliding_window_view(np.pad(X,((0,0),(1,1),(1,1)),mode="constant"),(3,3),axis=(1,2)).reshape(samples,-1,9);w=np.array([0.,.1,0.,.1,.6,.1,0.,.1,0.]);Y=p@w;n=int(.8*samples);fit=np.linalg.lstsq(p[:n].reshape(-1,9),Y[:n].ravel(),rcond=None)[0];pred=p[n:]@fit;err=np.mean((pred-Y[n:])**2)
    return result(dict(test_mse=err,test_mse_lt_1e_10=err<1e-10,heldout_maps=samples-n),kernel=fit.reshape(3,3))
@model("D19-F13","Physics-informed neural trial-function solver","Single hidden layer fixed tanh features, least-squares PDE residual training for 1D Poisson with hard Dirichlet boundary; analytic validation","normalized",dict(nodes=80,hidden=16,seed=42),dict(max_error_lt_01=True))
def pinn(nodes: 'int',hidden: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(20<=nodes<=2000 and 4<=hidden<=64 and nodes>hidden,"PINN feature bound");rng=np.random.default_rng(seed);w=rng.uniform(.5,4,hidden);b=rng.uniform(-2,2,hidden)
    def features(x: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        x=np.asarray(x)[:,None];a=np.tanh(x*w+b);d=(1-a*a)*w;dd=-2*a*(1-a*a)*w*w;g=x*(1-x);return g*a,-2*a+2*(1-2*x)*d+g*dd
    x=np.linspace(.01,.99,nodes);_,D=features(x);v=np.linalg.lstsq(D,np.full(nodes,-2.),rcond=1e-12)[0];z=np.linspace(0,1,101);U,R=features(z);u=U@v;err=np.max(abs(u-z*(1-z)))
    return result(dict(max_error=err,max_error_lt_01=err<.01,residual_rms=np.sqrt(np.mean((R@v+2)**2))),series={"x":z,"predicted":u,"reference":z*(1-z)})
@model("D19-F14","Linear autoencoder PCA reconstruction","Train low-rank tied linear encoder/decoder on training-only SVD and measure held-out synthetic design reconstruction","normalized",dict(samples=100,seed=13,latent=2),dict(test_mse_lt_1e_10=True))
def autoencoder(samples: 'int',seed: 'int',latent: 'int') -> 'dict[str, _EDAAny]':
    require(20<=samples<=10000 and 1<=latent<=4,"Data bound")
    rng=np.random.default_rng(seed);X=rng.normal(size=(samples,2))@np.array([[1.,2.,3.,4.],[2.,-1.,1.,0.]]);n=int(.8*samples);mean=X[:n].mean(0);_,_,V=np.linalg.svd(X[:n]-mean,full_matrices=False);W=V[:latent].T;z=(X[n:]-mean)@W;p=z@W.T+mean;err=np.mean((p-X[n:])**2)
    return result(dict(test_mse=err,test_mse_lt_1e_10=err<1e-10),latent=z[:50],reconstructed=p[:50])
@model("D19-F22","NSGA-II non-dominated ranking and crowding","Exact nondominated sorting and deterministic crowding-based population selection; one selection stage, no calibrated fitness or crossover","normalized",dict(objectives=[[1.,3.],[2.,2.],[3.,1.],[4.,4.]],keep=3),dict(first_front=3.))
def nsga(objectives: 'list[_EDAAny]',keep: 'int') -> 'dict[str, _EDAAny]':
    X=np.array(objectives,float);require(X.ndim==2 and 1<=keep<=len(X)<=1000 and 2<=X.shape[1]<=5,"Population bounds")
    rem=list(range(len(X)));fronts=[];selected=[]
    while rem:
        q=[i for i in rem if not any(np.all(X[j]<=X[i]) and np.any(X[j]<X[i]) for j in rem)];fronts.append(q);rem=[i for i in rem if i not in q]
    for q in fronts:
        if len(selected)+len(q)<=keep:selected.extend(q);continue
        d={i:0. for i in q}
        for k in range(X.shape[1]):
            order=sorted(q,key=lambda i:(X[i,k],i));d[order[0]]=d[order[-1]]=math.inf;span=X[order[-1],k]-X[order[0],k]
            if span>0:
                for a,b,c in zip(order,order[1:],order[2:]):d[b]+=(X[c,k]-X[a,k])/span
        selected.extend(sorted(q,key=lambda i:(-d[i],i))[:keep-len(selected)]);break
    return result(dict(first_front=len(fronts[0])),fronts=fronts,selected=selected)
@model("D19-F25","Budgeted tabular reinforcement learning","Seeded Q-learning on deterministic four-state line, action mask prevents invalid moves, finite reward feedback","normalized",dict(episodes=300,seed=1,alpha=.2,gamma=.9),dict(goal_reached=True))
def rl(episodes: 'int',seed: 'int',alpha: 'float',gamma: 'float') -> 'dict[str, _EDAAny]':
    require(10<=episodes<=5000 and 0<alpha<=1 and 0<gamma<1,"RL scope");rng=np.random.default_rng(seed);Q=np.zeros((4,2))
    def allowed(s: '_EDAAny') -> 'list[_EDAAny]':return [1] if s==0 else [0,1]
    for e in range(episodes):
        s=0
        for _ in range(20):
            a=rng.choice(allowed(s)) if rng.random()<.2 else max(allowed(s),key=lambda a:Q[s,a]);t=s+(1 if a else -1);reward=1 if t==3 else -.05;Q[s,a]+=alpha*(reward+(0 if t==3 else gamma*max(Q[t,b] for b in allowed(t)))-Q[s,a]);s=t
            if s==3:break
    s=0;path=[s]
    for _ in range(10):
        a=max(allowed(s),key=lambda a:Q[s,a]);s+=1 if a else -1;path.append(s)
        if s==3:break
    return result(dict(goal_reached=s==3),policy_path=path,q_table=Q)
