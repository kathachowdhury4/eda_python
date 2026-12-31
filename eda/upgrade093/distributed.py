"""Distributed conservative 3D FV diffusion, MPI slab decomposition and GPU rank
binding. CPU NumPy/SciPy or CUDA CuPy, host-staged MPI halo exchange. No
implicit fallback. Per-rank fields and manifest, no global field gather.
Run with an MPI-enabled Python interpreter.
"""
from dataclasses import dataclass as _phase_dataclass
from typing import Any as _EDAAny
import argparse,hashlib,json,math,os,time
from pathlib import Path
import numpy as np
from ..errors import (ValidationError, BackendUnavailableError, DistributedError, IntegrityError, public_error, classify)
from ..observability import emit, instrument, context, configure_logging
from ..architecture import report_cli_error
from ..artifacts import digest, atomic_json as _atomic_json
import logging

def require(ok: '_EDAAny',msg: '_EDAAny') -> None:
    if not ok:raise ValidationError(msg)

def split(n: '_EDAAny',ranks: '_EDAAny',rank: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    q,r=divmod(n,ranks);return rank*q+min(rank,r),q+(rank<r)

def atomic_json(path: '_EDAAny',value: '_EDAAny') -> None:
    _atomic_json(path,value,indent=2)

def collective(comm: '_EDAAny',fn: '_EDAAny') -> '_EDAAny':
    try:
        result=fn();error=None
    except Exception as exc:
        result=None;error=classify(exc)[0]
        emit(logging.ERROR,"mpi_rank_failed",error_code=error,error_type=type(exc).__name__,rank=comm.rank)
    codes=[code for code in comm.allgather(error) if code]
    if codes:
        if "BACKEND_UNAVAILABLE" in codes:raise BackendUnavailableError("CUDA unavailable; no CPU fallback")
        if "ARTIFACT_INTEGRITY_FAILURE" in codes:raise IntegrityError("Distributed artifact integrity failure")
        if all(code in ("INVALID_INPUT","RESOURCE_LIMIT") for code in codes):raise ValidationError("Distributed input rejected")
        raise DistributedError("Rank operation rejected")
    return result

@instrument("mpi_structured_run")
def run(config: '_EDAAny',output: '_EDAAny',comm: '_EDAAny') -> '_EDAAny':
    from mpi4py import MPI
    rank=comm.rank;nr=comm.size
    def parse() -> 'tuple[_EDAAny, ...]':
        require(type(config) is dict and set(config)<= {'shape','size','backend','tolerance','max_iter','contrast','preconditioner','memory_bytes','input_directory'},"Distributed project schema")
        sh=config['shape'];L=np.asarray(config['size'],float);backend=config.get('backend','cpu')
        require(type(sh) is list and len(sh)==3 and all(type(n) is int and 2<=n<=1024 for n in sh) and nr<=sh[0] and math.prod(sh)<=250_000_000,"Distributed grid budget")
        require(L.shape==(3,) and np.isfinite(L).all() and (L>0).all(),"Domain size")
        tol=config.get('tolerance',1e-9);mi=config.get('max_iter',10000);contrast=config.get('contrast',.5);pre=config.get('preconditioner','jacobi')
        require(backend in ('cpu','cuda') and type(tol) in (int,float) and 0<tol<.01 and type(mi) is int and 1<=mi<=100000 and type(contrast) in (int,float) and 0<=contrast<.95 and pre in ('jacobi','spectral_block','spectral_global'),"Execution policy")
        budget=config.get('memory_bytes',1_000_000_000);require(type(budget) is int and budget>0,"Per-rank memory budget")
        start,n=split(sh[0],nr,rank);estimate=(n+2)*sh[1]*sh[2]*8*32+2_000_000
        require(estimate<=budget,"Per-rank memory budget exceeded")
        return sh,L,backend,tol,mi,contrast,pre,start,n,estimate
    sh,L,backend,tol,mi,contrast,pre,start,n,estimate=collective(comm,parse)
    nodecomm=comm.Split_type(MPI.COMM_TYPE_SHARED);local_rank=nodecomm.rank;local_size=nodecomm.size;nodecomm.Free()
    def device() -> 'tuple[_EDAAny, ...] | None':
        if backend=='cpu':
            from scipy import fft
            return np,fft,'CPU'
        try:
            import cupy as cp
            from cupyx.scipy import fft
            count=cp.cuda.runtime.getDeviceCount()
            require(count>=local_size,"One CUDA device per local rank required")
            cp.cuda.Device(local_rank).use()
            free,total=cp.cuda.runtime.memGetInfo();require(estimate<=int(free*.75),"Insufficient CUDA memory")
            name=cp.cuda.runtime.getDeviceProperties(local_rank)['name']
            if isinstance(name,bytes):name=name.decode(errors='replace')
            return cp,fft,str(name)
        except Exception as e:raise BackendUnavailableError("CUDA unavailable; no CPU fallback") from e
    xp,fft,device_name=collective(comm,device)
    def host(v: '_EDAAny') -> '_EDAAny':return np.ascontiguousarray(v if backend=='cpu' else xp.asnumpy(v))
    def fft_call(fn: '_EDAAny',a: '_EDAAny',axis: '_EDAAny') -> '_EDAAny':
        return fn(a,type=2,axis=axis,norm='ortho',**({'workers':1} if backend=='cpu' else {}))
    def alloc() -> 'tuple[_EDAAny, ...]':
        h=L/np.asarray(sh);shape=(n,sh[1],sh[2])
        x=(xp.arange(start,start+n)+.5)*h[0];y=(xp.arange(sh[1])+.5)*h[1];z=(xp.arange(sh[2])+.5)*h[2]
        if 'input_directory' in config:
            root=Path(config['input_directory']);k0=np.load(root/'conductivity.npy',mmap_mode='r',allow_pickle=False);b0=np.load(root/'source.npy',mmap_mode='r',allow_pickle=False)
            require(k0.shape==b0.shape==tuple(sh),"Input field shape")
            k=xp.asarray(k0[start:start+n],dtype=xp.float64);b=xp.asarray(b0[start:start+n],dtype=xp.float64);reference=None
        else:
            sx=xp.sin(np.pi*x/L[0]);sy=xp.sin(np.pi*y/L[1]);sz=xp.sin(np.pi*z/L[2])
            reference=sx[:,None,None]*sy[None,:,None]*sz[None,None,:]
            kv=1+contrast*xp.sin(2*np.pi*x/L[0]);dk=contrast*2*np.pi/L[0]*xp.cos(2*np.pi*x/L[0])
            k=xp.broadcast_to(kv[:,None,None],shape).copy()
            b=k*(sum((np.pi/L)**2))*reference-dk[:,None,None]*(np.pi/L[0])*xp.cos(np.pi*x/L[0])[:,None,None]*sy[None,:,None]*sz[None,None,:]
        require(bool(xp.isfinite(k).all()) and bool((k>0).all()) and bool(xp.isfinite(b).all()),"Finite positive material field")
        return h,shape,x,y,z,k,b,reference
    h,shape,x,y,z,k,b,reference=collective(comm,alloc)
    left=rank-1 if rank>0 else MPI.PROC_NULL;right=rank+1 if rank<nr-1 else MPI.PROC_NULL
    def halo(a: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        lo=np.empty(shape[1:],float);hi=np.empty(shape[1:],float)
        comm.Sendrecv(host(a[-1]),dest=right,sendtag=11,recvbuf=lo,source=left,recvtag=11)
        comm.Sendrecv(host(a[0]),dest=left,sendtag=12,recvbuf=hi,source=right,recvtag=12)
        return (xp.asarray(lo) if left!=MPI.PROC_NULL else None,xp.asarray(hi) if right!=MPI.PROC_NULL else None)
    klo,khi=halo(k)
    diag=xp.zeros(shape);links=[]
    for ax in range(3):
        lo=[slice(None)]*3;hi=lo.copy();lo[ax]=slice(None,-1);hi[ax]=slice(1,None);lo,hi=tuple(lo),tuple(hi)
        g=2/(1/k[lo]+1/k[hi])/h[ax]**2;diag[lo]+=g;diag[hi]+=g;links.append((lo,hi,g))
        if ax!=0:
            for side in (0,-1):
                ii=[slice(None)]*3;ii[ax]=side;ii=tuple(ii);diag[ii]+=2*k[ii]/h[ax]**2
    glo=2*k[0]/h[0]**2 if klo is None else 2/(1/k[0]+1/klo)/h[0]**2
    ghi=2*k[-1]/h[0]**2 if khi is None else 2/(1/k[-1]+1/khi)/h[0]**2
    diag[0]+=glo;diag[-1]+=ghi
    def mat(a: '_EDAAny') -> '_EDAAny':
        lo,hi=halo(a);out=diag*a
        for l,r,g in links:out[l]-=g*a[r];out[r]-=g*a[l]
        if lo is not None:out[0]-=glo*lo
        if hi is not None:out[-1]-=ghi*hi
        return out
    def dot(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return comm.allreduce(float(xp.sum(a*b)),op=MPI.SUM)
    def norm(a: '_EDAAny') -> '_EDAAny':return math.sqrt(max(dot(a,a),0))
    prec = _make_preconditioner(pre, comm, MPI, nr, sh, rank, n, xp, fft, fft_call, host, shape, h, k, diag)
    # Explicit synchronized start; no global arrays.
    return _solve_and_publish(_DistributedIteration(comm, MPI, xp, shape, b, prec, dot, norm, mat, tol, mi, reference), _PartitionBoundary(left, right, glo, ghi, k, h), _PartitionOutput(output, rank, start, estimate, device_name, x, y, z, host, backend, nr, sh, pre))

def main(argv: '_EDAAny'=None) -> '_EDAAny':
    from mpi4py import MPI
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('project',type=Path);a.add_argument('output',type=Path);v=a.parse_args(argv)
    comm=MPI.COMM_WORLD
    configure_logging()
    shared=comm.bcast(__import__("uuid").uuid4().hex if comm.rank==0 else None,root=0)
    with context(shared):return _main_run(v,comm)

def _main_run(v: '_EDAAny',comm: '_EDAAny') -> 'int':
    try:
        doc=collective(comm,lambda:json.loads(v.project.read_text()));result=run(doc,v.output,comm)
        if comm.rank==0:print(json.dumps(result,allow_nan=False))
    except Exception as e:
        if comm.rank==0:report_cli_error(e)
        return 1
    return 0


def _make_preconditioner(pre: '_EDAAny', comm: '_EDAAny', MPI: '_EDAAny', nr: '_EDAAny', sh: '_EDAAny', rank: '_EDAAny', n: '_EDAAny', xp: '_EDAAny', fft: '_EDAAny', fft_call: '_EDAAny', host: '_EDAAny', shape: '_EDAAny', h: '_EDAAny', k: '_EDAAny', diag: '_EDAAny') -> '_EDAAny':
    if pre=='spectral_block':
        def prepare() -> '_EDAAny':
            require(hasattr(fft,'dst') and hasattr(fft,'idst'),"Backend DST unavailable")
            ref=float(xp.exp(xp.mean(xp.log(k))));lam=xp.zeros(shape)
            for ax,s in enumerate(shape):
                eig=4*ref/h[ax]**2*xp.sin(np.pi*xp.arange(1,s+1)/(2*s))**2
                dims=[1]*3;dims[ax]=s;lam+=eig.reshape(dims)
            return lam
        lam=collective(comm,prepare)
        def prec(r: '_EDAAny') -> '_EDAAny':
            a=r
            for ax in range(3):a=fft_call(fft.dst,a,ax)
            a/=lam
            for ax in range(3):a=fft_call(fft.idst,a,ax)
            return a
    elif pre=='spectral_global':
        require(nr<=sh[1],"Global spectral transpose requires at least one y plane per rank")
        collective(comm,lambda:require(hasattr(fft,'dst') and hasattr(fft,'idst'),"Backend DST unavailable"))
        xs=[split(sh[0],nr,j) for j in range(nr)]
        ys=[split(sh[1],nr,j) for j in range(nr)]
        ystart,yn=ys[rank];nz=sh[2]
        # All-to-all slab transpose: x-local/full-y -> full-x/y-local.
        def exchange(a: '_EDAAny',forward: '_EDAAny') -> '_EDAAny':
            if forward:
                send=[host(a[:,j:j+c,:]).ravel() for j,c in ys]
                recvshape=[(c,yn,nz) for j,c in xs];axis=0
            else:
                send=[host(a[j:j+c,:,:]).ravel() for j,c in xs]
                recvshape=[(n,c,nz) for j,c in ys];axis=1
            sc=np.array([len(v) for v in send],dtype=np.int32);rc=np.array([math.prod(v) for v in recvshape],dtype=np.int32)
            sd=np.r_[0,np.cumsum(sc[:-1],dtype=np.int64)].astype(np.int32);rd=np.r_[0,np.cumsum(rc[:-1],dtype=np.int64)].astype(np.int32)
            sb=np.concatenate(send);rb=np.empty(int(rc.sum()),float)
            comm.Alltoallv([sb,sc,sd,MPI.DOUBLE],[rb,rc,rd,MPI.DOUBLE])
            chunks=[rb[int(d):int(d+c)].reshape(shape) for d,c,shape in zip(rd,rc,recvshape)]
            return xp.asarray(np.concatenate(chunks,axis=axis))
        logsum=comm.allreduce(float(xp.sum(xp.log(k))),op=MPI.SUM);ref=math.exp(logsum/math.prod(sh))
        sx=4*ref/h[0]**2*xp.sin(np.pi*xp.arange(1,sh[0]+1)/(2*sh[0]))**2
        sy=4*ref/h[1]**2*xp.sin(np.pi*xp.arange(ystart+1,ystart+yn+1)/(2*sh[1]))**2
        sz=4*ref/h[2]**2*xp.sin(np.pi*xp.arange(1,nz+1)/(2*nz))**2
        lam=sx[:,None,None]+sy[None,:,None]+sz[None,None,:]
        def prec(r: '_EDAAny') -> '_EDAAny':
            a=fft_call(fft.dst,r,1);a=fft_call(fft.dst,a,2)
            a=exchange(a,True);a=fft_call(fft.dst,a,0);a/=lam;a=fft_call(fft.idst,a,0);a=exchange(a,False)
            a=fft_call(fft.idst,a,2);return fft_call(fft.idst,a,1)
    else:
        def prec(r: '_EDAAny') -> '_EDAAny':return r/diag
    return prec


@_phase_dataclass(frozen=True)
class _DistributedIteration:
    """Explicit data contract for a numerical execution phase."""
    comm: _EDAAny
    MPI: _EDAAny
    xp: _EDAAny
    shape: tuple[int, ...]
    b: _EDAAny
    prec: _EDAAny
    dot: _EDAAny
    norm: _EDAAny
    mat: _EDAAny
    tol: float
    mi: int
    reference: _EDAAny


@_phase_dataclass(frozen=True)
class _PartitionBoundary:
    """Explicit data contract for a numerical execution phase."""
    left: int
    right: int
    glo: _EDAAny
    ghi: _EDAAny
    k: _EDAAny
    h: np.ndarray


@_phase_dataclass(frozen=True)
class _PartitionOutput:
    """Explicit data contract for a numerical execution phase."""
    output: str | Path
    rank: int
    start: int
    estimate: int
    device_name: str
    x: _EDAAny
    y: _EDAAny
    z: _EDAAny
    host: _EDAAny
    backend: str
    nr: int
    sh: list[int]
    pre: str


def _solve_and_publish(iteration: _DistributedIteration, boundary: _PartitionBoundary, publication: _PartitionOutput) -> dict[str, _EDAAny] | None:
    comm, MPI, xp, shape, b, prec, dot, norm, mat, tol, mi, reference = iteration.comm, iteration.MPI, iteration.xp, iteration.shape, iteration.b, iteration.prec, iteration.dot, iteration.norm, iteration.mat, iteration.tol, iteration.mi, iteration.reference
    left, right, glo, ghi, k, h = boundary.left, boundary.right, boundary.glo, boundary.ghi, boundary.k, boundary.h
    output, rank, start, estimate, device_name, x, y, z, host, backend, nr, sh, pre = publication.output, publication.rank, publication.start, publication.estimate, publication.device_name, publication.x, publication.y, publication.z, publication.host, publication.backend, publication.nr, publication.sh, publication.pre
    comm.Barrier();t0=time.perf_counter()
    u=xp.zeros(shape);r=b.copy();z0=prec(r);p=z0.copy();rz=dot(r,z0);scale=max(norm(b),1e-30);it=0
    while norm(r)>tol*scale and it<mi:
        ap=mat(p);den=dot(p,ap);require(den>0 and math.isfinite(den),"PCG positive curvature")
        a=rz/den;u+=a*p;r-=a*ap;zz=prec(r);new=dot(r,zz);it+=1
        if new<=0:break
        p=zz+(new/rz)*p;rz=new
    residual=norm(mat(u)-b)/scale
    require(math.isfinite(residual) and residual<=max(3*tol,1e-12),"Distributed PCG convergence")
    elapsed=comm.allreduce(time.perf_counter()-t0,op=MPI.MAX)
    error=norm(u-reference)/norm(reference) if reference is not None else None
    local_flux=0.
    if left==MPI.PROC_NULL:local_flux-=float(xp.sum(glo*u[0]))
    if right==MPI.PROC_NULL:local_flux-=float(xp.sum(ghi*u[-1]))
    for ax in (1,2):
        for side in (0,-1):
            ii=[slice(None)]*3;ii[ax]=side;ii=tuple(ii);local_flux-=float(xp.sum(2*k[ii]*u[ii]/h[ax]**2))
    flux=comm.allreduce(local_flux,op=MPI.SUM)*float(np.prod(h));source=comm.allreduce(float(xp.sum(b)),op=MPI.SUM)*float(np.prod(h))
    balance=abs(flux+source)/max(abs(flux),abs(source),1e-30)
    root=Path(output)
    collective(comm,lambda:root.mkdir(parents=True,exist_ok=False) if rank==0 else None);comm.Barrier()
    def save() -> 'dict[_EDAAny, _EDAAny]':
        name=f'rank_{rank:05}.npz';path=root/name;tmp=root/(name+'.tmp')
        with tmp.open('wb') as f:
            np.savez_compressed(f,field=host(u),axis_x=host(x),axis_y=host(y),axis_z=host(z),conductivity=host(k));f.flush();os.fsync(f.fileno())
        os.replace(tmp,path)
        import socket
        return dict(rank=rank,start=start,cells=math.prod(shape),shape=list(shape),file=name,sha256=digest(path),device=device_name,hostname=socket.gethostname(),estimated_bytes=estimate)
    row=collective(comm,save);rows=comm.gather(row,root=0)
    if rank==0:
        result=dict(backend=backend,ranks=nr,hosts=len({r['hostname'] for r in rows}),global_cells=math.prod(sh),iterations=it,relative_residual=residual,relative_manufactured_error=error,relative_conservation=balance,solve_seconds=elapsed,preconditioner=pre,rank_partitions=rows,scope="Actual MPI execution; CUDA qualification only if CUDA backend executes on devices")
        atomic_json(root/'manifest.json',result);return result
    return None


if __name__=='__main__':raise SystemExit(main())
