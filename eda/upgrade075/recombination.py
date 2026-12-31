"""Original nondegenerate SRH + radiative + Auger pair recombination.
Positive frozen coefficients yield effective lifetimes for SG solves. The
actual nonlinear rate is separately checked after each Gummel iteration.
"""
from typing import Any as _EDAAny
import numpy as np
from ..spec import require
from ..upgrade063.poisson_boltzmann import _array

def material(spec: 'dict[_EDAAny, _EDAAny]',shape: '_EDAAny',ni: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    require(type(spec) is dict and set(spec)=={'tau_n_s','tau_p_s','n1_m3','p1_m3','radiative_m3_s','auger_n_m6_s','auger_p_m6_s'},'Recombination material schema')
    out={k:_array(v,shape,k in ('tau_n_s','tau_p_s','n1_m3','p1_m3')) for k,v in spec.items()}
    require(all(np.all(out[k]>=0) for k in ('radiative_m3_s','auger_n_m6_s','auger_p_m6_s')),'Nonnegative radiative/Auger coefficients')
    require(np.max(abs(out['n1_m3']*out['p1_m3']/ni**2-1))<=1e-6,'SRH trap detailed balance n1*p1=ni²')
    return out

def coefficient(n: '_EDAAny',p: '_EDAAny',m: '_EDAAny') -> '_EDAAny':
    K=1/(m['tau_p_s']*(n+m['n1_m3'])+m['tau_n_s']*(p+m['p1_m3']))+m['radiative_m3_s']+m['auger_n_m6_s']*n+m['auger_p_m6_s']*p
    require(np.isfinite(K).all() and np.all(K>0),'Invalid pair recombination coefficient')
    return K

def rate(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny',m: '_EDAAny') -> '_EDAAny':return coefficient(n,p,m)*(n*p-ni*ni)

def frozen(n: '_EDAAny',p: '_EDAAny',ni: '_EDAAny',m: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    K=coefficient(n,p,m)
    return K,1/(K*p),ni*ni/p,1/(K*n),ni*ni/n
