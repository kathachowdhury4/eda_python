"""Conservative matrix-free cell-centred 3D heat/electrical diffusion.
Orthogonal Cartesian mesh; diagonal anisotropic heterogeneous conductivity.
Dirichlet, inward Neumann and Robin boundaries. Implicit transient capacity.
CPU NumPy and explicit CUDA CuPy backend; no silent device fallback.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from ..spec import require

FACES=('xmin','xmax','ymin','ymax','zmin','zmax')

def _finite_scalar(v: '_EDAAny') -> '_EDAAny':
    return type(v) in (int,float) and math.isfinite(v)

@_eda_instrument("upgrade091.fv3d.solve")
def solve(shape: 'list[_EDAAny]',size: 'list[_EDAAny]',conductivity: '_EDAAny',source: '_EDAAny',boundary: 'dict[_EDAAny, _EDAAny]',memory_bytes: 'int',backend: 'str'='cpu',tolerance: 'float'=1e-10,max_iter: 'int'=15000,capacity: '_EDAAny'=None,initial: '_EDAAny'=None,dt: '_EDAAny'=None,steps: 'int'=1,return_field: 'bool'=True,_progress: '_EDAAny'=None,_check: '_EDAAny'=None,preconditioner: 'str'="jacobi") -> 'dict[_EDAAny, _EDAAny]':
    require(type(shape) is list and len(shape)==3 and all(type(v) is int and 2<=v<=256 for v in shape), "3D grid")
    require(type(size) is list and len(size)==3 and all(_finite_scalar(v) and v>0 for v in size),"Grid dimensions")
    require(type(memory_bytes) is int and memory_bytes>0 and backend in ('cpu','cuda') and 0<tolerance<.01 and type(max_iter) is int and 1<=max_iter<=100000,"Memory/solver policy")
    require(preconditioner in ("jacobi","spectral") and (preconditioner!="spectral" or backend=="cpu"),"Preconditioner/backend combination")
    n=math.prod(shape);require(not return_field or n<=350000,"JSON field output budget; use live runtime or diagnostics only");estimated=n*8*(46 if preconditioner=="spectral" else 40)+2_000_000
    require(estimated<=memory_bytes,"Conservative matrix-free memory budget exceeded")
    if backend=='cuda':
        try:
            import cupy as xp
            free,total=xp.cuda.runtime.memGetInfo()
        except Exception as e:raise ValueError("CUDA device/runtime unavailable; no CPU fallback") from e
        require(estimated<=int(free*.75),"Insufficient available GPU memory")
    else:xp=np
    def field(v: '_EDAAny',positive: 'bool'=False) -> '_EDAAny':
        a=xp.asarray(v,dtype=xp.float64)
        try:a=xp.broadcast_to(a,shape)
        except ValueError as e:raise ValueError("Field shape") from e
        require(bool(xp.isfinite(a).all()) and (not positive or bool((a>0).all())),"Invalid physical field")
        return a
    if isinstance(conductivity,dict):
        require(set(conductivity)=={'x','y','z'},"Diagonal tensor axes")
        k=[field(conductivity[a],True) for a in ('x','y','z')]
    else:k=[field(conductivity,True)]*3
    require(type(boundary) is dict and set(boundary)==set(FACES),"All six boundary faces required")
    h=np.asarray(size)/np.asarray(shape);V=float(np.prod(h));areas=V/h
    diag=xp.zeros(shape);rhs=field(source)*V;src=float(xp.sum(rhs));links=[];edge=[]
    anchored=False
    for ax in range(3):
        lo=[slice(None)]*3;hi=lo.copy();lo[ax]=slice(None,-1);hi[ax]=slice(1,None);lo,hi=tuple(lo),tuple(hi)
        # series half-cell resistances, exact conservation across material jumps
        g=areas[ax]/(h[ax]/(2*k[ax][lo])+h[ax]/(2*k[ax][hi]))
        diag[lo]+=g;diag[hi]+=g;links.append((lo,hi,g))
        for side in (0,1):
            name=FACES[2*ax+side];b=boundary[name];require(type(b) is dict and b.get('kind') in ('dirichlet','neumann','robin'),"Boundary kind")
            ii=[slice(None)]*3;ii[ax]=0 if side==0 else -1;ii=tuple(ii);kind=b['kind']
            if kind=='neumann':
                require(set(b)=={'kind','value'} and _finite_scalar(b['value']),"Inward flux density")
                q=b['value']*areas[ax];rhs[ii]+=q;edge.append((name,ii,None,q))
            else:
                require(set(b)==({'kind','value'} if kind=='dirichlet' else {'kind','value','coefficient'}) and _finite_scalar(b['value']),"Boundary value")
                R=h[ax]/(2*k[ax][ii])
                if kind=='robin':
                    require(_finite_scalar(b['coefficient']) and b['coefficient']>0,"Robin coefficient");R=R+1/b['coefficient']
                G=areas[ax]/R;diag[ii]+=G;rhs[ii]+=G*b['value'];edge.append((name,ii,G,b['value']));anchored=True
    transient=capacity is not None or initial is not None or dt is not None
    require(type(steps) is int and 1<=steps<=2000,"Step count")
    if transient:
        require(capacity is not None and initial is not None and _finite_scalar(dt) and dt>0,"Transient inputs")
        mass=field(capacity,True)*V/dt;x=field(initial).copy()
    else:
        require(steps==1 and anchored,"Steady system needs a reference temperature/voltage")
        mass=0.;x=xp.zeros(shape)
    d=diag+mass;require(bool((d>0).all()),"Nonpositive diagonal")
    def mat(v: '_EDAAny') -> '_EDAAny':
        y=d*v
        for lo,hi,g in links:
            y[lo]-=g*v[hi];y[hi]-=g*v[lo]
        return y
    def norm(v: '_EDAAny') -> 'float':return float(xp.linalg.norm(v.ravel()))
    def dot(a: '_EDAAny',b: '_EDAAny') -> 'float':return float(xp.vdot(a.ravel(),b.ravel()))
    if preconditioner=="spectral":
        from ..upgrade092.spectral import inverse
        precondition=inverse(shape,h,areas,k,mass,boundary)
    else:precondition=lambda v:v/d
    history=[]
    for step in range(steps):
        if _check: _check()
        old=x.copy();b=rhs+mass*old;r=b-mat(x);scale=max(norm(b),1e-30);z=precondition(r);p=z.copy();rz=dot(r,z);it=0
        while norm(r)>tolerance*scale and it<max_iter:
            if _check and it%10==0:_check()
            Ap=mat(p);den=dot(p,Ap);require(den>0 and math.isfinite(den),"PCG positive curvature")
            a=rz/den;x+=a*p;r-=a*Ap;z=precondition(r);new=dot(r,z);it+=1
            if new==0:break
            p=z+(new/rz)*p;rz=new
        residual=norm(mat(x)-b)/scale;require(residual<=max(3*tolerance,1e-12) and bool(xp.isfinite(x).all()),"PCG convergence")
        flux={}
        for name,ii,G,val in edge:
            flux[name]=float(-val*x[ii].size if G is None else xp.sum(G*(x[ii]-val)))
        stored=float(xp.sum(mass*(x-old))) if transient else 0.
        balance=abs(sum(flux.values())+stored-src)/max(abs(src),sum(abs(q) for q in flux.values()),abs(stored),1e-30)
        absolute_balance=abs(sum(flux.values())+stored-src)
        require(absolute_balance<=max(1e-12,10*tolerance*math.sqrt(n)*scale),"Global conservation gate")
        history.append(dict(step=step+1,time=(step+1)*dt if transient else None,residual=residual,iterations=it,outward_flux=flux,stored_rate=stored,source_rate=src,relative_balance=balance,absolute_balance=absolute_balance))
        if _progress:_progress((step+1)*dt if transient else 0.,xp.asnumpy(x) if backend=="cuda" else x.copy(),history[-1])
    if backend=='cuda':
        device=xp.cuda.runtime.getDeviceProperties(xp.cuda.Device().id);name=device.get('name','unknown')
        if isinstance(name,bytes):name=name.decode(errors='replace')
        result=xp.asnumpy(x) if return_field else None
    else:name='CPU';result=x if return_field else None
    return dict(**({"preconditioner":preconditioner} if preconditioner!="jacobi" else {}),backend=backend,device=name,cells=n,estimated_peak_working_bytes=estimated,history=history,minimum=float(xp.min(x)),maximum=float(xp.max(x)),field=None if result is None else result.tolist(),scope="3D orthogonal conservative diffusion; no arbitrary CAD, nonlinear constitutive law, or GPU qualification unless actual CUDA run")
