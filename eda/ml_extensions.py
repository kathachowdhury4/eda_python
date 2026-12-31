"""Bounded Gaussian-process surrogate and acquisition; no calibrated process data."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from scipy.special import ndtr
from .spec import alternate_model as model,result,require,positive,nonnegative

def gp_posterior(x: '_EDAAny',y: '_EDAAny',predict: '_EDAAny',length_scale: '_EDAAny',variance: '_EDAAny',noise: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    X=np.asarray(x,float);Y=np.asarray(y,float);P=np.asarray(predict,float)
    positive(length_scale=length_scale,variance=variance,noise=noise);require(X.ndim==P.ndim==2 and Y.ndim==1 and 1<=len(X)<=500 and len(X)==len(Y) and 1<=X.shape[1]<=20 and 1<=len(P)<=500 and P.shape[1]==X.shape[1],'GP training/prediction shape')
    def kernel(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return variance*np.exp(-.5*np.sum(((a[:,None,:]-b[None,:,:])/length_scale)**2,axis=2))
    C=kernel(X,X)+noise*np.eye(len(X));cross=kernel(X,P);fact=cho_factor(C,lower=True);mean=cross.T@cho_solve(fact,Y);var=variance-np.sum(cross*cho_solve(fact,cross),axis=0);require(np.min(var)>=-1e-8*variance,'Negative GP posterior variance');return mean,np.sqrt(np.maximum(var,0))

@model('D19-F05','Gaussian-process surrogate','Zero-mean fixed RBF kernel with observation-noise variance; Cholesky posterior, no hyperparameter training; optional held-out measurements','arbitrary',dict(x=[[0.]],y=[2.],predict=[[0.],[1.]],length_scale=1.,variance=1.,noise=1.,heldout_x=[[1.]],heldout_y=[math.exp(-.5)]),dict(first_prediction=1.,first_std=math.sqrt(.5),heldout_mae=0.))
def gp(x: 'list[_EDAAny]',y: 'list[_EDAAny]',predict: 'list[_EDAAny]',length_scale: 'float',variance: 'float',noise: 'float',heldout_x: 'list[_EDAAny]',heldout_y: 'list[_EDAAny]') -> 'dict[str, _EDAAny]':
    mean,sd=gp_posterior(x,y,predict,length_scale,variance,noise);h,hs=gp_posterior(x,y,heldout_x,length_scale,variance,noise);require(len(h)==len(heldout_y),'Holdout measurement count');return result(dict(first_prediction=mean[0],first_std=sd[0],heldout_mae=float(np.mean(abs(h-np.asarray(heldout_y,float))))),predictions=mean,posterior_std=sd,heldout_predictions=h,scope='User-specified evaluation samples; not necessarily independent process groups')

def improvement(mean: '_EDAAny',std: '_EDAAny',best: '_EDAAny',xi: '_EDAAny') -> '_EDAAny':
    require(len(mean)==len(std) and 1<=len(mean)<=10000,'Acquisition vector length');m=np.asarray(mean,float);s=np.asarray(std,float);require(m.ndim==s.ndim==1 and min(s)>=0,'Standard deviation must be nonnegative');nonnegative(xi=xi);gain=best-m-xi;out=np.maximum(gain,0);mask=s>0;z=gain[mask]/s[mask];out[mask]=gain[mask]*ndtr(z)+s[mask]*np.exp(-.5*z*z)/math.sqrt(2*math.pi);return np.maximum(out,0)
@model('D19-F19','Expected improvement acquisition','Gaussian minimization EI, including deterministic zero-variance limit','arbitrary',dict(mean=[0.,0.],std=[0.,1.],best=0.,xi=0.),dict(best_index=1,max_ei=1/math.sqrt(2*math.pi)))
def ei(mean: 'list[_EDAAny]',std: 'list[_EDAAny]',best: 'float',xi: 'float') -> 'dict[str, _EDAAny]':
    out=improvement(mean,std,best,xi);return result(dict(best_index=int(np.argmax(out)),max_ei=float(max(out))),acquisition=out)

@model('D19-F18','Finite-candidate Bayesian optimization','One-step minimization acquisition on unobserved candidate points using fixed RBF GP; recommends but does not evaluate objective','arbitrary',dict(x=[[0.]],y=[0.],candidates=[[0.],[1.],[-1.]],length_scale=1.,variance=1.,noise=.01,xi=0.),dict(best_index=1))
def bayes(x: 'list[_EDAAny]',y: 'list[_EDAAny]',candidates: 'list[_EDAAny]',length_scale: 'float',variance: 'float',noise: 'float',xi: 'float') -> 'dict[str, _EDAAny]':
    mean,std=gp_posterior(x,y,candidates,length_scale,variance,noise);acq=improvement(mean,std,min(y),xi);observed={tuple(z) for z in x};eligible=[i for i,z in enumerate(candidates) if tuple(z) not in observed];require(eligible,'No unobserved candidate');idx=max(eligible,key=lambda i:(acq[i],-i));return result(dict(best_index=idx,max_ei=acq[idx]),candidate=candidates[idx],posterior_mean=mean,posterior_std=std,acquisition=acq,eligible_indices=eligible)
