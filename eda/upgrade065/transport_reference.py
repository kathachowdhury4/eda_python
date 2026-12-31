"""Independent positive Markov uniformization for larger conservative grids.
No sparse exponential or dense matrix exponential calls. The Poisson-series
tail is bounded; substep stochastic contraction preserves mass and positivity.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from mpmath import mp
from ..spec import require
def reference(fid: '_EDAAny',p: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    with mp.workdps(65):
        def m(x: '_EDAAny') -> '_EDAAny':return mp.mpf(x)
        if fid=='D01-F06':
            n=len(p['forward']);q=m(p['speed'])/m(p['dx']);h=1/(2*m(p['tau']));rate=q+h;initial=list(map(m,p['forward']+p['backward']))
            def transition(x: '_EDAAny') -> '_EDAAny':
                a=x[:n];b=x[n:];return [(q*a[(i-1)%n]+h*b[i])/rate for i in range(n)]+[(q*b[(i+1)%n]+h*a[i])/rate for i in range(n)]
        elif fid=='D02-F03':
            n=len(p['concentration']);D=[m(p['d0'])*(1+m(p['scale'])*m(d)) for d in p['defects']];rates=[2*D[i]*D[i+1]/(D[i]+D[i+1])/m(p['dx'])**2 for i in range(n-1)];left=[mp.mpf(0)]+rates;right=rates+[mp.mpf(0)];rate=max(a+b for a,b in zip(left,right));initial=list(map(m,p['concentration']))
            def transition(x: '_EDAAny') -> 'list[_EDAAny]':
                out=[]
                for i,v in enumerate(x):
                    z=(1-(left[i]+right[i])/rate)*v
                    if i:z+=left[i]*x[i-1]/rate
                    if i+1<n:z+=right[i]*x[i+1]/rate
                    out.append(z)
                return out
        else:raise KeyError(fid)
        require(rate>0 and 2<=n<=1000,'Uniformization reference mesh/rate')
        mu=rate*m(p['dt'])*p['steps'];sub=max(1,int(mp.ceil(mu/8)));require(sub<=10000,'Reference uniformization substep budget')
        z=mu/sub;tail_total=mp.mpf(0);x=initial
        for _ in range(sub):
            term=x.copy();w=mp.exp(-z);out=[w*a for a in term];mass=w;k=0
            while True:
                k+=1;term=transition(term);w*=z/k;mass+=w;out=[a+w*b for a,b in zip(out,term)]
                # Geometric bound on remaining Poisson tail after the mode.
                if k+1>z:
                    tail=w*z/(k+1)/(1-z/(k+2))
                    if tail<mp.mpf('1e-51')/sub:tail_total+=tail;break
                require(k<=512,'Reference series tail budget')
            x=out
        arr=np.array(list(map(float,x)));require(np.min(arr)>=0,'Uniformization positivity')
        return arr,dict(method='independent stochastic uniformization',poisson_tail_bound=float(tail_total),substeps=sub)
