"""Matrix-free anisotropic 3D screened Poisson PCG, CPU or optional CUDA."""
from __future__ import annotations
from typing import Any
import time
import numpy as np
from eda.spec import require
from eda.errors import BackendUnavailableError
from eda.observability import instrument

def _apply(x: Any,weights: tuple[float,float,float],screen: float,xp: Any) -> Any:
    out=(2*sum(weights)+screen)*x
    for axis,w in enumerate(weights):
        a=[slice(None)]*3;b=a.copy()
        a[axis]=slice(1,None);b[axis]=slice(None,-1)
        out[tuple(a)]-=w*x[tuple(b)]
        out[tuple(b)]-=w*x[tuple(a)]
    return out

@instrument("upgrade096.hpc.poisson")
def poisson(shape: list[int], anisotropy: list[float], screen: float=0., backend: str="cpu",
            tolerance: float=1e-9, max_iterations: int=500, memory_budget_mb: int=512, rhs: list[Any]|None=None, return_field: bool=False) -> dict[str,Any]:
    require(len(shape)==3 and all(type(x) is int and 4<=x<=256 for x in shape) and len(anisotropy)==3 and all(np.isfinite(k) and k>0 for k in anisotropy),"HPC grid")
    require(np.isfinite(screen) and screen>=0 and 0<tolerance<1 and 0<max_iterations<=5000 and backend in ("cpu","cuda"),"HPC controls")
    estimated=int(np.prod(shape))*8*12
    require(estimated<=memory_budget_mb*1024**2,"Matrix-free memory budget")
    if backend=="cuda":
        try:
            import cupy as xp
            require(xp.cuda.runtime.getDeviceCount()>0,"CUDA device unavailable")
        except ImportError as exc:
            raise BackendUnavailableError("CuPy is not installed; no CPU fallback claimed") from exc
    else:
        xp=np
    start=time.perf_counter()
    vectors=[xp.arange(1,n+1,dtype=xp.float64)/(n+1) for n in shape]
    modes=[(1,1,1),(2,3,1),(3,2,4),(4,1,2)]
    exact=xp.zeros(shape,dtype=xp.float64);load=xp.zeros_like(exact)
    w=tuple(k*(n+1)**2 for k,n in zip(anisotropy,shape))
    for idx,m in enumerate(modes):
        basis=xp.sin(np.pi*m[0]*vectors[0])[:,None,None]*xp.sin(np.pi*m[1]*vectors[1])[None,:,None]*xp.sin(np.pi*m[2]*vectors[2])[None,None,:]
        eigen=screen+sum(4*k*np.sin(np.pi*j/(2*(n+1)))**2 for k,j,n in zip(w,m,shape))
        exact+=basis/(idx+1);load+=eigen*basis/(idx+1)
    if rhs is not None:
        load=xp.asarray(rhs,dtype=xp.float64)
        require(load.shape==tuple(shape) and bool(xp.isfinite(load).all()),"Finite RHS with matching grid shape")
    x=xp.zeros_like(load);r=load.copy();p=r.copy()
    rr=float(xp.sum(r*r));initial=rr;iterations=0
    while rr>initial*tolerance**2 and iterations<max_iterations:
        ap=_apply(p,w,screen,xp);den=float(xp.sum(p*ap))
        require(den>0 and np.isfinite(den),"Non-positive CG curvature")
        alpha=rr/den;x+=alpha*p;r-=alpha*ap
        new=float(xp.sum(r*r));p=r+(new/rr)*p;rr=new;iterations+=1
    residual=float(xp.linalg.norm(_apply(x,w,screen,xp)-load)/max(float(xp.linalg.norm(load)),1e-300))
    error=float(xp.linalg.norm(x-exact)/xp.linalg.norm(exact)) if rhs is None else None
    return {"status":"PASS" if residual<=tolerance*2 else "NOT_CONVERGED","backend":backend,
            "degrees_of_freedom":int(np.prod(shape)),"relative_residual":residual,
            "manufactured_relative_error":error,"iterations":iterations,"estimated_working_bytes":estimated,
            "elapsed_s":time.perf_counter()-start,"field":(x.tolist() if backend=="cpu" else xp.asnumpy(x).tolist()) if return_field else None,"method":"matrix-free CG; uniform diagonal preconditioner equivalent to identity"}
