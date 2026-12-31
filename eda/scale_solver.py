"""Bounded 3D Poisson reference solver with separable DST-I direct strategy.
Actual volumetric grid, no assembled dense matrix, independent manufactured solution.
Uniform isotropic homogeneous Dirichlet box only; not a general FEM or PDK signoff.
"""
from typing import Any as _EDAAny
from dataclasses import dataclass
import logging
import math
import time
import numpy as np
from scipy.fft import dstn, idstn
from .spec import require, result
from .errors import NumericalError

LOG = logging.getLogger(__name__)

@dataclass(frozen=True)
class PoissonBox:
    shape: tuple[int, int, int]
    lengths_m: tuple[float, float, float] = (1., 1., 1.)
    max_dofs: int = 4_200_000
    def __post_init__(self: 'PoissonBox') -> None:
        require(len(self.shape)==3 and all(type(n) is int and 4<=n<=256 for n in self.shape),"Invalid grid")
        require(len(self.lengths_m)==3 and all(isinstance(x,(int,float)) and math.isfinite(x) and x>0 for x in self.lengths_m),"Invalid lengths")
        require(math.prod(self.shape)<=self.max_dofs<=4_200_000,"Grid memory budget")

    @property
    def spacing(self: 'PoissonBox') -> 'tuple[_EDAAny, ...]':return tuple(L/(n+1) for n,L in zip(self.shape,self.lengths_m))

def discrete_laplacian(u: '_EDAAny',spacing: '_EDAAny') -> '_EDAAny':
    """Independent stencil for verification, zero values on boundary."""
    r=np.zeros_like(u)
    for axis,h in enumerate(spacing):
        r+=2*u/(h*h)
        a=[slice(None)]*3;b=a.copy();a[axis]=slice(1,None);b[axis]=slice(None,-1)
        r[tuple(a)]-=u[tuple(b)]/(h*h);r[tuple(b)]-=u[tuple(a)]/(h*h)
    return r

def solve_poisson(box:PoissonBox,source:np.ndarray,workers:int=1) -> 'tuple[_EDAAny, ...]':
    require(type(workers) is int and 1<=workers<=8,"Worker budget")
    f=np.asarray(source,dtype=np.float64)
    require(f.shape==box.shape and np.isfinite(f).all(),"Invalid source")
    eig=[4*np.sin(np.pi*np.arange(1,n+1)/(2*(n+1)))**2/h**2 for n,h in zip(box.shape,box.spacing)]
    spec=dstn(f,type=1,norm="ortho",workers=workers)
    spec/=eig[0][:,None,None]+eig[1][None,:,None]+eig[2][None,None,:]
    u=idstn(spec,type=1,norm="ortho",workers=workers)
    residual=np.linalg.norm((discrete_laplacian(u,box.spacing)-f).ravel())/max(np.linalg.norm(f.ravel()),1e-250)
    if not np.isfinite(u).all() or not math.isfinite(residual) or residual>1e-8:
        raise NumericalError("3D Poisson residual above acceptance threshold")
    return u,float(residual)

def manufactured_case(n:int,workers:int=1) -> 'dict[_EDAAny, _EDAAny]':
    box=PoissonBox((n,n,n));t=time.perf_counter()
    x=np.arange(1,n+1)/(n+1)
    # Two independent nontrivial spatial modes; continuum manufactured RHS.
    s=np.sin(np.pi*x);q=np.sin(2*np.pi*x);a=s[:,None,None]*s[None,:,None]*s[None,None,:]
    b=q[:,None,None]*s[None,:,None]*q[None,None,:]
    exact=a+.2*b;source=3*np.pi**2*a+1.8*np.pi**2*b
    u,res=solve_poisson(box,source,workers)
    err=float(np.linalg.norm((u-exact).ravel())/np.linalg.norm(exact.ravel()))
    elapsed=time.perf_counter()-t
    LOG.info("Poisson scale DOFs=%d residual=%.3g error=%.3g",n**3,res,err)
    return dict(n=n,dofs=n**3,relative_discrete_residual=res,relative_continuum_l2_error=err,seconds=elapsed,
                method="SciPy FFT DST-I, float64 CPU",passed=res<1e-8 and err<4/(n+1)**2)
def scale_campaign(levels: 'tuple[_EDAAny, ...]'=(24,48,96,160),workers: 'int'=2) -> 'dict[str, _EDAAny]':
    rows=[manufactured_case(n,workers) for n in levels]
    for a,b in zip(rows,rows[1:]):
        b["observed_order"]=math.log(a["relative_continuum_l2_error"]/b["relative_continuum_l2_error"])/math.log((b["n"]+1)/(a["n"]+1))
    passed=all(r["passed"] for r in rows) and all(1.85<=x["observed_order"]<=2.15 for x in rows[1:])
    return result(dict(cases=len(rows),largest_dofs=max(r["dofs"] for r in rows),passed=passed),levels=rows,
                  scope="Analytic manufactured scalar homogeneous Dirichlet Poisson box; no arbitrary geometry, EM signoff or hardware certification.")
