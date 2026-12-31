"""Actual bounded optimizers and Gaussian-process surrogate/selection models."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.special import ndtr
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF,ConstantKernel
from .ml import regression,CONST
from .spec import model,result,require,positive,nonnegative
@model("D19-F05","Gaussian process surrogate","Gaussian process regression with fixed RBF kernel and group holdout; constant-target reference fixture","arbitrary",dict(**CONST,length_scale=1.),dict(first_prediction=3.),rtol=1e-5)
def gp(x: '_EDAAny',y: '_EDAAny',groups: '_EDAAny',heldout: '_EDAAny',predict: '_EDAAny',length_scale: 'float') -> 'dict[str, _EDAAny]':
    positive(length_scale=length_scale)
    return regression(x,y,groups,heldout,predict,GaussianProcessRegressor(kernel=ConstantKernel(1.,constant_value_bounds="fixed")*RBF(length_scale,length_scale_bounds="fixed"),alpha=1e-8,normalize_y=True,optimizer=None))
@model("D19-F19","Expected improvement acquisition","Minimization Gaussian predictive mean/standard deviation; analytic EI","arbitrary",dict(mean=1.,sigma=1.,incumbent=1.,xi=0.),dict(expected_improvement=1/math.sqrt(2*math.pi)))
def expected_improvement(mean: 'float',sigma: 'float',incumbent: 'float',xi: 'float') -> 'dict[str, _EDAAny]':
    nonnegative(sigma=sigma,xi=xi);gap=incumbent-mean-xi
    if sigma==0:return result({"expected_improvement":max(gap,0.)})
    z=gap/sigma;ei=gap*ndtr(z)+sigma*math.exp(-z*z/2)/math.sqrt(2*math.pi)
    return result({"expected_improvement":max(float(ei),0.)})
@model("D19-F18","Finite-candidate Bayesian optimization","Sequential GP posterior and expected improvement over a bounded 1D grid with known synthetic objective oracle","arbitrary",dict(grid=[-2.,-1.,0.,1.,2.],target=1.,iterations=5,length_scale=1.),dict(best_x=1.,best_objective=0.))
def bayes(grid: 'list[_EDAAny]',target: 'float',iterations: 'int',length_scale: 'float') -> 'dict[str, _EDAAny]':
    positive(length_scale=length_scale);require(2<=len(grid)<=200 and len(set(grid))==len(grid) and 2<=iterations<=len(grid),"Grid/iteration limit")
    X=np.asarray(grid).reshape(-1,1);seen=[0,len(grid)-1];hist=[]
    def val(i: '_EDAAny') -> '_EDAAny':return (grid[i]-target)**2
    while len(seen)<iterations:
        y=np.array([val(i) for i in seen]);m=GaussianProcessRegressor(kernel=RBF(length_scale,length_scale_bounds="fixed"),normalize_y=True,optimizer=None,alpha=1e-8).fit(X[seen],y)
        left=[i for i in range(len(grid)) if i not in seen];mu,sig=m.predict(X[left],return_std=True)
        acq=[expected_improvement(float(a),float(b),float(min(y)),0.)["metrics"]["expected_improvement"] for a,b in zip(mu,sig)]
        j=left[int(np.argmax(acq))];seen.append(j);hist.append({"index":j,"x":grid[j],"acquisition":max(acq),"objective":val(j)})
    best=min(seen,key=val);return result({"best_x":grid[best],"best_objective":val(best),"evaluations":len(seen)},history=hist)
@model("D19-F20","Constrained expected improvement","Product of EI and probability of independent normal constraint <= bound; rank supplied posterior candidates","arbitrary",dict(means=[0.,1.],sigmas=[1.,1.],constraint_means=[5.,-5.],constraint_sigmas=[1.,1.],incumbent=2.,bound=0.),dict(selected_index=1))
def constrained(means: 'list[_EDAAny]',sigmas: 'list[_EDAAny]',constraint_means: 'list[_EDAAny]',constraint_sigmas: 'list[_EDAAny]',incumbent: 'float',bound: 'float') -> 'dict[str, _EDAAny]':
    require(len(means)==len(sigmas)==len(constraint_means)==len(constraint_sigmas)>0 and min(sigmas+constraint_sigmas)>=0,"Posterior vectors")
    values=[]
    for m,s,c,cs in zip(means,sigmas,constraint_means,constraint_sigmas):
        p=float(ndtr((bound-c)/cs)) if cs else float(c<=bound);values.append(expected_improvement(m,s,incumbent,0.)["metrics"]["expected_improvement"]*p)
    return result({"selected_index":int(np.argmax(values))},acquisition=values)
@model("D19-F21","Genetic quadratic design search","Seeded real-valued population, tournament selection, crossover and mutation on bounded quadratic objective","arbitrary",dict(target=[.25,-.5],bound=2.,population=40,generations=60,seed=17),dict(near_optimum=True))
def genetic(target: 'list[_EDAAny]',bound: 'float',population: 'int',generations: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    positive(bound=bound);require(1<=len(target)<=20 and max(map(abs,target))<=bound and 6<=population<=300 and 1<=generations<=500 and 0<=seed<=2**32-1,"Optimization limits")
    rng=np.random.default_rng(seed);t=np.asarray(target);p=rng.uniform(-bound,bound,(population,len(t)))
    def score(x: '_EDAAny') -> '_EDAAny':return np.square(x-t).sum(axis=-1)
    best=[];history=[]
    for k in range(generations):
        f=score(p);idx=np.argsort(f);elite=p[idx[:2]].copy();history.append(float(f[idx[0]]));children=list(elite)
        while len(children)<population:
            a,b=rng.integers(population,size=(2,3));pa=p[a[np.argmin(f[a])]];pb=p[b[np.argmin(f[b])]];w=rng.random(len(t));child=w*pa+(1-w)*pb+rng.normal(0,bound*.05*(1-k/generations)+1e-6,len(t));children.append(np.clip(child,-bound,bound))
        p=np.array(children)
    i=int(np.argmin(score(p)));x=p[i];v=float(score(x));return result({"best_objective":v,"near_optimum":v<.01},{"generation":list(range(len(history))),"best_objective":history},best=x)
@model("D19-F23","Particle swarm quadratic search","Seeded bounded PSO with inertia and personal/global best attraction","arbitrary",dict(target=[.25,-.5],bound=2.,particles=30,iterations=70,seed=17),dict(near_optimum=True))
def pso(target: 'list[_EDAAny]',bound: 'float',particles: 'int',iterations: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    positive(bound=bound);require(1<=len(target)<=20 and max(map(abs,target))<=bound and 4<=particles<=300 and 1<=iterations<=500 and 0<=seed<=2**32-1,"PSO limits")
    rng=np.random.default_rng(seed);t=np.asarray(target);x=rng.uniform(-bound,bound,(particles,len(t)));v=np.zeros_like(x);pb=x.copy()
    def score(x: '_EDAAny') -> '_EDAAny':return np.square(x-t).sum(axis=-1)
    history=[]
    for k in range(iterations):
        idx=np.argmin(score(pb));gb=pb[idx];history.append(float(score(gb)));v=.65*v+1.4*rng.random(x.shape)*(pb-x)+1.4*rng.random(x.shape)*(gb-x);x=np.clip(x+v,-bound,bound);better=score(x)<score(pb);pb[better]=x[better]
    best=pb[np.argmin(score(pb))];obj=float(score(best));return result({"best_objective":obj,"near_optimum":obj<.01},{"iteration":list(range(len(history))),"best_objective":history},best=best)
@model("D19-F24","Simulated annealing design search","Seeded Metropolis search in bounded finite candidate grid, synthetic quadratic cost","arbitrary",dict(grid=[-2.,-1.,0.,1.,2.],target=1.,iterations=500,seed=17),dict(best_objective=0.,best_x=1.))
def anneal(grid: 'list[_EDAAny]',target: 'float',iterations: 'int',seed: 'int') -> 'dict[str, _EDAAny]':
    require(2<=len(grid)<=10000 and 1<=iterations<=10000 and 0<=seed<=2**32-1,"Annealing bounds")
    rng=np.random.default_rng(seed);cur=best=0;obj=lambda i:(grid[i]-target)**2
    for k in range(iterations):
        candidate=int(rng.integers(len(grid)));T=max(1e-6,1-k/iterations);delta=obj(candidate)-obj(cur)
        if delta<=0 or rng.random()<math.exp(-delta/T):cur=candidate
        if obj(cur)<obj(best):best=cur
    return result({"best_objective":obj(best),"best_x":grid[best]})
@model("D20-F06","Design knowledge graph traversal","Bounded directed adjacency BFS from a source entity to a target; graph evidence path not inferred facts","graph",dict(edges=[["BRD","DESIGN"],["DESIGN","RUN"],["RUN","RESULT"]],source="BRD",target="RESULT"),dict(found=True,hops=3))
def knowledge_graph(edges: 'list[_EDAAny]',source: 'str',target: 'str') -> 'dict[str, _EDAAny]':
    from collections import deque
    require(1<=len(edges)<=5000 and all(len(e)==2 for e in edges),"Graph size");adj={}
    for a,b in edges:adj.setdefault(a,[]).append(b)
    q=deque([source]);p={source:None}
    while q:
        a=q.popleft()
        if a==target:break
        for b in adj.get(a,[]):
            if b not in p:p[b]=a;q.append(b)
    if target not in p:return result({"found":False,"hops":-1},path=[])
    path=[];a=target
    while a is not None:path.append(a);a=p[a]
    return result({"found":True,"hops":len(path)-1},path=path[::-1])
