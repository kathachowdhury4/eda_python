"""Shared-memory slab domain-decomposed Poisson CG with exact local DST block preconditioners."""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math,time,resource,platform
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from scipy.sparse.linalg import LinearOperator,cg
from scipy.fft import dstn,idstn
from .scale_solver import PoissonBox,discrete_laplacian,manufactured_case
from .spec import require
def solve(box: '_EDAAny',source: '_EDAAny',workers: 'int'=2,tolerance: 'float'=1e-9) -> 'tuple[_EDAAny, ...]':
    require(type(workers)is int and 1<=workers<=4 and workers<=box.shape[0] and box.shape[0]%workers==0 and 0<tolerance<=1e-6,'Partition and tolerance bounds')
    f=np.asarray(source,dtype=float);require(f.shape==box.shape and np.isfinite(f).all() and np.linalg.norm(f)>0,'Invalid source')
    nx,ny,nz=box.shape;step=nx//workers;hs=box.spacing;parts=[(i*step,(i+1)*step) for i in range(workers)]
    ev=[4*np.sin(np.pi*np.arange(1,n+1)/(2*(n+1)))**2/h**2 for n,h in zip((step,ny,nz),hs)]
    inv=1/(ev[0][:,None,None]+ev[1][None,:,None]+ev[2][None,None,:]);iterations=0
    with ThreadPoolExecutor(max_workers=workers) as pool:
      def mv(x: '_EDAAny') -> '_EDAAny':
        a=x.reshape(box.shape)
        def local(ab: '_EDAAny') -> '_EDAAny':
          lo,hi=ab;r=discrete_laplacian(a[lo:hi],hs)
          if lo:r[0]-=a[lo-1]/hs[0]**2
          if hi<nx:r[-1]-=a[hi]/hs[0]**2
          return r
        return np.concatenate(list(pool.map(local,parts))).ravel()
      def pc(x: '_EDAAny') -> '_EDAAny':
        a=x.reshape(box.shape)
        def local(ab: '_EDAAny') -> '_EDAAny':
          lo,hi=ab;return idstn(dstn(a[lo:hi],type=1,norm='ortho')*inv,type=1,norm='ortho')
        return np.concatenate(list(pool.map(local,parts))).ravel()
      def callback(_: '_EDAAny') -> None:
        nonlocal iterations;iterations+=1
      op=LinearOperator((f.size,f.size),matvec=mv,dtype=float);pre=LinearOperator(op.shape,matvec=pc,dtype=float)
      u,info=cg(op,f.ravel(),M=pre,rtol=tolerance,atol=0.,maxiter=500,callback=callback)
    u=u.reshape(box.shape);res=float(np.linalg.norm(discrete_laplacian(u,hs)-f)/np.linalg.norm(f))
    require(info==0 and res<=max(1e-8,10*tolerance),'Decomposed solve failed to converge')
    return u,dict(workers=workers,iterations=iterations,relative_residual=res,slabs=parts,scope='CPU shared-memory threads with explicit slab halo, no multi-node transport')
def benchmark(n: '_EDAAny',workers: 'int'=2) -> '_EDAAny':
    s=np.sin(np.pi*np.arange(1,n+1)/(n+1));exact=s[:,None,None]*s[None,:,None]*s[None,None,:];f=3*np.pi**2*exact
    t=time.perf_counter();u,r=solve(PoissonBox((n,n,n)),f,workers);r.update(dofs=n**3,seconds=time.perf_counter()-t,peak_process_rss_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,host=platform.machine(),relative_l2_error=float(np.linalg.norm(u-exact)/np.linalg.norm(exact)));r['grade']=100*(1-r['relative_l2_error']);return r

@_eda_instrument("decomposition031.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    from pathlib import Path
    import json
    from .workflow031 import seal
    require(set(spec)=={'shape','workers','lengths_m','source'},'Decomposition project schema')
    box=PoissonBox(tuple(spec['shape']),tuple(spec['lengths_m']))
    u,r=solve(box,np.asarray(spec['source'],dtype=float),spec['workers'])
    d=Path(dest);d.mkdir(parents=True,exist_ok=False);np.save(d/'potential.npy',u,allow_pickle=False)
    (d/'project.json').write_text(json.dumps(spec));(d/'results.json').write_text(json.dumps(r));seal(d);return r
