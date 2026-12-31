"""Shared bounded numeric contracts for the U085 research engineering kernels."""
from typing import Any as _EDAAny
import numpy as np
from ..spec import require
def scalar(v: 'float | int',lo: '_EDAAny'=None,hi: '_EDAAny'=None) -> 'float':
    require(type(v) in (int,float) and np.isfinite(v),"Finite real scalar required")
    require((lo is None or v>=lo) and (hi is None or v<=hi),"Scalar out of domain")
    return float(v)
def positive(v: '_EDAAny') -> '_EDAAny':return scalar(v,1e-300)
def integer(v: 'int',lo: 'int'=1,hi: 'int'=100000) -> 'int':
    require(type(v) is int and lo<=v<=hi,"Integer outside budget");return v
def vector(x: '_EDAAny',n: '_EDAAny'=None,lo: '_EDAAny'=None,maxlen: 'int'=100000) -> '_EDAAny':
    a=np.asarray(x,float);require(a.ndim==1 and 0<len(a)<=maxlen and (n is None or len(a)==n) and np.isfinite(a).all(),"Vector contract")
    require(lo is None or np.all(a>=lo),"Vector out of domain");return a
def matrix(x: '_EDAAny',n: '_EDAAny'=None,maxn: 'int'=1024) -> '_EDAAny':
    a=np.asarray(x,float);require(a.ndim==2 and min(a.shape)>0 and max(a.shape)<=maxn and (n is None or a.shape==n) and np.isfinite(a).all(),"Matrix contract");return a
def complex_matrix(x: '_EDAAny',n: '_EDAAny'=None,maxn: 'int'=64) -> '_EDAAny':
    a=np.asarray(x,float);require(a.ndim==3 and a.shape[2]==2 and min(a.shape[:2])>0 and max(a.shape[:2])<=maxn and (n is None or a.shape[:2]==n) and np.isfinite(a).all(),"Complex matrix [real,imag]");return a[:,:,0]+1j*a[:,:,1]
def crows(a: '_EDAAny') -> '_EDAAny':
    a=np.asarray(a);return np.stack((a.real,a.imag),axis=-1).tolist()
def finite(x: '_EDAAny') -> '_EDAAny':
    a=np.asarray(x,float);require(np.isfinite(a).all(),"Nonfinite output");return a.tolist()
