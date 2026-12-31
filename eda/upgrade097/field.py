"""Variable-coefficient matrix-free 3D elliptic solve with spectral preconditioner."""
from __future__ import annotations
from typing import Any
import time
import numpy as np
from scipy.fft import dstn,idstn
from eda.spec import require
from eda.errors import BackendUnavailableError,NumericalError
from eda.observability import instrument

def _harmonic(a: Any,b: Any) -> Any:
    return 2*a*b/(a+b)

def _apply(x: Any,k: Any,weights: tuple[float,float,float],screen: float,xp: Any) -> Any:
    out=screen*x
    for axis,w in enumerate(weights):
        a=[slice(None)]*3;b=a.copy();a[axis]=slice(1,None);b[axis]=slice(None,-1)
        a=tuple(a);b=tuple(b)
        flux=w*_harmonic(k[a],k[b])*(x[a]-x[b])
        out[a]+=flux;out[b]-=flux
        for idx in (0,-1):
            sl=[slice(None)]*3;sl[axis]=idx;sl=tuple(sl)
            out[sl]+=w*k[sl]*x[sl]
    return out

def _material(raw: Any,shape: tuple[int,int,int],xp: Any) -> Any:
    k=xp.asarray(raw,dtype=xp.float64)
    if k.ndim==0:
        k=xp.full(shape,float(k))
    require(k.shape==shape and bool(xp.isfinite(k).all()) and float(k.min())>0,"Positive variable conductivity field")
    return k

def _backends(backend: str) -> tuple[Any,Any,Any]:
    if backend=="cpu":
        return np,dstn,idstn
    try:
        import cupy as cp
        from cupyx.scipy.fft import dstn as cdstn,idstn as cidstn
        if cp.cuda.runtime.getDeviceCount()==0:
            raise BackendUnavailableError("CUDA device unavailable")
        return cp,cdstn,cidstn
    except ImportError as exc:
        raise BackendUnavailableError("CUDA spectral backend unavailable") from exc

@instrument("upgrade097.field.solve")
def solve(shape: list[int],conductivity: float|list[Any],rhs: list[Any],screen: float=0.,
          tolerance: float=1e-9,max_iterations: int=400,backend: str="cpu",
          memory_budget_mb: int=512,return_field: bool=True) -> dict[str,Any]:
    require(len(shape)==3 and all(type(n) is int and 4<=n<=256 for n in shape) and np.isfinite(screen) and screen>=0
            and 0<tolerance<1 and 1<=max_iterations<=5000 and backend in ("cpu","cuda"),"Variable diffusion controls")
    n=int(np.prod(shape));estimated=n*8*18
    require(estimated<=memory_budget_mb*1024**2,"Spectral solver memory budget")
    xp,forward,inverse=_backends(backend);start=time.perf_counter()
    dims=tuple(shape);k=_material(conductivity,dims,xp);b=xp.asarray(rhs,dtype=xp.float64)
    require(b.shape==dims and bool(xp.isfinite(b).all()),"Finite RHS with matching grid shape")
    w=tuple((n+1.)**2 for n in dims)
    kref=float(xp.sqrt(k.min()*k.max()))
    eigen=screen+sum((4*kref*weight*xp.sin(np.pi*xp.arange(1,N+1)/(2*(N+1)))**2).reshape(tuple(N if i==axis else 1 for i in range(3)))
           for axis,(weight,N) in enumerate(zip(w,dims)))
    def precondition(r: Any) -> Any:
        return inverse(forward(r,type=1,norm="ortho")/eigen,type=1,norm="ortho")
    x=xp.zeros_like(b);r=b.copy();z=precondition(r);p=z.copy()
    rz=float(xp.sum(r*z));norm=max(float(xp.linalg.norm(b)),1e-300);history=[float(xp.linalg.norm(r))/norm]
    for _ in range(max_iterations):
        if history[-1]<=tolerance:
            break
        ap=_apply(p,k,w,screen,xp);den=float(xp.sum(p*ap))
        if den<=0 or not np.isfinite(den) or rz<=0:
            raise NumericalError("Nonpositive PCG curvature")
        alpha=rz/den;x+=alpha*p;r-=alpha*ap
        history.append(float(xp.linalg.norm(r))/norm)
        if history[-1]<=tolerance:
            break
        z=precondition(r);new=float(xp.sum(r*z));p=z+(new/rz)*p;rz=new
    residual=float(xp.linalg.norm(_apply(x,k,w,screen,xp)-b)/norm)
    field=(x.tolist() if backend=="cpu" else xp.asnumpy(x).tolist()) if return_field else None
    return {"status":"PASS" if residual<=2*tolerance else "NOT_CONVERGED","backend":backend,
            "degrees_of_freedom":n,"contrast":float(k.max()/k.min()),"relative_residual":residual,
            "iterations":len(history)-1,"residual_history":history,"estimated_working_bytes":estimated,
            "elapsed_s":time.perf_counter()-start,"field":field,"boundary":"Homogeneous Dirichlet; scalar harmonic face diffusion"}
