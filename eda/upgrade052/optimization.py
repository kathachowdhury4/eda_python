"""Dimensionless, reproducible design-space optimization with explicit bounds."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import positive,require,result

def _quadratic(target: '_EDAAny',bound: '_EDAAny',n: '_EDAAny',k: '_EDAAny',seed: '_EDAAny',minimum: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    positive(bound=bound);require(1<=len(target)<=20 and max(map(abs,target))<=bound and minimum<=n<=300 and 1<=k<=500 and 0<=seed<2**32,'Optimization bounds')
    return np.asarray(target,float)/bound,np.random.default_rng(seed)

def _physical(score: '_EDAAny',bound: '_EDAAny') -> 'float':return float(np.longdouble(score)*np.longdouble(bound)**2)

def genetic(target: '_EDAAny',bound: '_EDAAny',population: '_EDAAny',generations: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    t,rng=_quadratic(target,bound,population,generations,seed,6);d=len(t);p=rng.uniform(-1,1,(population,d));hist=[];div=[]
    def score(x: '_EDAAny') -> '_EDAAny':return np.sum((x-t)**2,axis=-1)
    for k in range(generations):
        f=score(p);idx=np.argsort(f,kind='stable');hist.append(_physical(f[idx[0]],bound));div.append(float(np.mean(np.std(p,axis=0))))
        n=population-2;contest=rng.integers(population,size=(n,2,3));winners=np.take_along_axis(contest,np.argmin(f[contest],axis=2)[...,None],axis=2)[...,0];a,b=p[winners[:,0]],p[winners[:,1]]
        w=rng.random((n,d));noise=rng.normal(0,max(.002,.1*(1-k/generations)),(n,d));p=np.vstack([p[idx[:2]],np.clip(w*a+(1-w)*b+noise,-1,1)])
    f=score(p);i=int(np.argmin(f));v=_physical(f[i],bound)
    return result(dict(best_objective=v,near_optimum=v<.01),series=dict(generation=list(range(generations+1)),best_objective=hist+[v]),best=p[i]*bound,normalized_optimality_gap=float(f[i]),objective_lower_bound=0.,population_diversity=div,evaluations=population*(generations+1))

def pso(target: '_EDAAny',bound: '_EDAAny',particles: '_EDAAny',iterations: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    t,rng=_quadratic(target,bound,particles,iterations,seed,4);x=rng.uniform(-1,1,(particles,len(t)));v=np.zeros_like(x);pb=x.copy();hist=[]
    def score(z: '_EDAAny') -> '_EDAAny':return np.sum((z-t)**2,axis=-1)
    pf=score(pb)
    for i in range(iterations):
        j=int(np.argmin(pf));hist.append(_physical(pf[j],bound));g=pb[j];w=.9-.5*i/max(1,iterations-1)
        v=np.clip(w*v+1.5*rng.random(x.shape)*(pb-x)+1.5*rng.random(x.shape)*(g-x),-.5,.5);x=np.clip(x+v,-1,1);f=score(x);better=f<pf;pb[better]=x[better];pf[better]=f[better]
    j=int(np.argmin(pf));obj=_physical(pf[j],bound)
    return result(dict(best_objective=obj,near_optimum=obj<.01),series=dict(iteration=list(range(iterations+1)),best_objective=hist+[obj]),best=pb[j]*bound,normalized_optimality_gap=float(pf[j]),objective_lower_bound=0.,evaluations=particles*(iterations+1))

def anneal(grid: '_EDAAny',target: '_EDAAny',iterations: '_EDAAny',seed: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(2<=len(grid)<=10000 and 1<=iterations<=10000 and 0<=seed<2**32,'Annealing bounds')
    rng=np.random.default_rng(seed);cost=(np.asarray(grid,float)-target)**2;cur=best=0;accept=0;uphill=0
    scale=max(float(np.ptp(cost)),np.finfo(float).tiny)
    for k in range(iterations):
        cand=int(rng.integers(len(grid)));delta=float(cost[cand]-cost[cur])/scale;T=max(1e-6,1-k/iterations)
        if delta<=0 or rng.random()<math.exp(-delta/T):
            accept+=1;uphill+=delta>0;cur=cand
        if cost[cur]<cost[best]:best=cur
    lower=float(cost.min());best_cost=float(cost[best])
    return result(dict(best_objective=best_cost,best_x=grid[best]),best_index=best,accepted_moves=accept,uphill_moves=uphill,objective_lower_bound=lower,optimality_gap=best_cost-lower,search_iterations=iterations)

def rl(episodes: '_EDAAny',seed: '_EDAAny',alpha: '_EDAAny',gamma: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(10<=episodes<=5000 and 0<=seed<2**32 and 0<alpha<=1 and 0<gamma<1,'RL limits')
    rng=np.random.default_rng(seed);q=np.zeros((4,2));goals=0;visits=np.zeros((4,2),int)
    def greedy(s: '_EDAAny') -> 'int':return 1 if s==0 or q[s,1]>q[s,0] else 0
    for _ in range(episodes):
        s=0
        for step in range(20):
            if rng.random()<.2:a=1 if s==0 else int(rng.integers(2))
            else:a=greedy(s)
            t=s+(1 if a else -1);r=1. if t==3 else -.05;visits[s,a]+=1
            q[s,a]+=alpha*(r+(0. if t==3 else gamma*q[t,greedy(t)])-q[s,a]);s=t
            if s==3:goals+=1;break
    path=[0]
    for _ in range(10):
        s=path[-1];path.append(s+(1 if greedy(s) else -1))
        if path[-1]==3:break
    qstar=np.zeros((4,2));V=[-.05+gamma*(-.05+gamma),-.05+gamma,1.,0.]
    qstar[0,1]=V[0];qstar[1,1]=V[1];qstar[2,1]=1.;qstar[1,0]=-.05+gamma*V[0];qstar[2,0]=-.05+gamma*V[1]
    bell=[]
    for s in range(3):
        for a in ([1] if s==0 else [0,1]):
            t=s+(1 if a else -1);bell.append(abs(q[s,a]-((1. if t==3 else -.05)+gamma*(0. if t==3 else q[t,greedy(t)]))))
    return result(dict(goal_reached=path[-1]==3),policy_path=path,q_table=q,exact_optimal_q=qstar,bellman_residual=max(bell),optimal_q_sup_error=float(np.max(abs(q-qstar))),episode_goal_count=goals,state_action_visits=visits)
