"""Rank-owned unstructured isoparametric FEM assembly and MPI PCG.
Offline partition uses local element overlap only; no global sparse matrix and
no replicated global solution during execution. GPU CSR via cupyx, staged MPI.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,json,math,os,hashlib,time
from pathlib import Path
import numpy as np
from ..errors import BackendUnavailableError,IntegrityError
from ..observability import instrument,context,configure_logging
from ..architecture import report_cli_error
from .distributed import split,collective,atomic_json,digest,require
from .fem import quadrature,geom,_load,select_dirichlet,material_tensors

@_eda_instrument("upgrade093.distributed_fem.prepare")
def prepare(mesh: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',boundary: '_EDAAny',ranks: 'int',destination: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    x=np.asarray(mesh['nodes'],float);t=np.asarray(mesh['tets'],int);m=np.asarray(mesh['materials']);ref=np.asarray(mesh['reference_nodes'])
    require(type(ranks) is int and 1<=ranks<=128,"MPI partition count")
    fixed,values=select_dirichlet(x,t,ref,mesh['boundary'],boundary)
    free=np.setdiff1d(np.arange(len(x)),fixed);nd=len(free);require(nd>=ranks,"Too few unknowns for ranks")
    dof=np.full(len(x),-1,int);dof[free]=np.arange(nd);bc=np.zeros(len(x));bc[fixed]=values
    material_tensors(m,conductivity)
    root=Path(destination);root.mkdir(parents=True,exist_ok=False)
    files=[]
    for rank in range(ranks):
        start,count=split(nd,ranks,rank);ed=dof[t];mask=np.any((ed>=start)&(ed<start+count),axis=1);e=t[mask]
        name=f'partition_{rank:05}.npz';p=root/name
        np.savez_compressed(p,points=x[e],dof=dof[e],fixed_value=bc[e],materials=m[mask],reference=ref,node_ids=free[start:start+count])
        files.append(dict(file=name,sha256=digest(p),start=start,count=count,local_elements=int(mask.sum())))
    np.savez_compressed(root/'boundary.npz',fixed=fixed,values=values,nodes=x)
    doc=dict(ranks=ranks,unknowns=nd,nodes=len(x),elements=len(t),conductivity=conductivity,source=source,partitions=files,boundary_sha256=digest(root/'boundary.npz'))
    atomic_json(root/'partition.json',doc);return doc

@_eda_instrument("upgrade093.distributed_fem.solve_partition")
def solve_partition(directory: '_EDAAny',output: '_EDAAny',comm: '_EDAAny',backend: 'str'='cpu',tol: 'float'=1e-9,maxiter: 'int'=10000,memory_bytes: 'int'=1_000_000_000) -> 'dict[_EDAAny, _EDAAny] | None':
    from mpi4py import MPI
    from scipy.sparse import coo_matrix
    rank=comm.rank;nr=comm.size;root=Path(directory)
    def load() -> 'tuple[_EDAAny, ...]':
        doc=json.loads((root/'partition.json').read_text());require(doc['ranks']==nr and 0<tol<.01 and 1<=maxiter<=100000,"Partition rank/solver mismatch")
        p=doc['partitions'][rank];f=root/p['file'];require(f.name==p['file'] and f.parent==root,"Partition path scope")
        if digest(f)!=p['sha256']:raise IntegrityError("Partition identity mismatch")
        require(f.stat().st_size<=memory_bytes,"Partition compressed budget")
        with np.load(f,allow_pickle=False) as z:data={k:z[k] for k in z.files}
        e=len(data['points']);nd=data['dof'].shape[1]
        require(e*nd*nd*40+sum(a.nbytes for a in data.values())+p['count']*100<=memory_bytes,"Local assembly budget")
        return doc,p,data
    doc,part,data=collective(comm,load);start=part['start'];n=part['count'];total=doc['unknowns']
    def assemble() -> 'tuple[_EDAAny, ...]':
        N,dN,W=quadrature(data['reference']);rows=[];cols=[];vals=[];b=np.zeros(n)
        local_ids={str(k) for k in np.unique(data['materials'])}
        tensor=material_tensors(data['materials'],{k:v for k,v in doc['conductivity'].items() if k in local_ids})
        for i in range(0,len(data['points']),256):
            x=data['points'][i:i+256];ed=data['dof'][i:i+256];bc=data['fixed_value'][i:i+256];m=data['materials'][i:i+256]
            weight,grad=geom(x,N,dN,W);K=np.einsum('eqic,ecd,eqjd,eq->eij',grad,np.array([tensor[str(k)] for k in m]),grad,weight,optimize=True)
            points=np.einsum('qn,eni->eqi',N,x);load=np.einsum('qn,eq,eq->en',N,_load(doc['source'],points),weight,optimize=True)
            load-=np.einsum('eij,ej->ei',K,bc)
            owned=(ed>=start)&(ed<start+n);er,lr=np.nonzero(owned);np.add.at(b,ed[er,lr]-start,load[er,lr])
            rr=np.broadcast_to((ed[er,lr]-start)[:,None],(len(er),ed.shape[1]));cc=ed[er];good=cc>=0
            rows.append(rr[good]);cols.append(cc[good]);vals.append(K[er,lr][good])
        A=coo_matrix((np.concatenate(vals),(np.concatenate(rows),np.concatenate(cols))),shape=(n,total)).tocsr()
        A.sum_duplicates();A.sort_indices();return A,b
    A,b=collective(comm,assemble)
    # Determine exact off-rank ghost requests from sparse column structure.
    cuts=np.array([split(total,nr,i)[0] for i in range(nr)]+[total]);ghost=np.unique(A.indices[(A.indices<start)|(A.indices>=start+n)])
    requests=[ghost[(ghost>=cuts[j])&(ghost<cuts[j+1])].astype(np.int64) for j in range(nr)]
    incoming=comm.alltoall([a.tolist() for a in requests]);incoming=[np.asarray(a,int)-start for a in incoming]
    require(all(((a>=0)&(a<n)).all() for a in incoming),"Unexpected ghost ownership")
    columns=A.indices.copy();local=(columns>=start)&(columns<start+n)
    columns[local]-=start;columns[~local]=n+np.searchsorted(ghost,columns[~local])
    from scipy.sparse import csr_matrix
    compact=csr_matrix((A.data,columns,A.indptr),shape=(n,n+len(ghost)));diagonal=compact[:,:n].diagonal()
    require(np.isfinite(diagonal).all() and (diagonal>0).all(),"Local positive stiffness diagonal")
    shared=comm.Split_type(MPI.COMM_TYPE_SHARED);lr,ls=shared.rank,shared.size;shared.Free()
    def device() -> 'tuple[_EDAAny, ...] | None':
        require(backend in ('cpu','cuda'),"Backend policy")
        if backend=='cpu':return np,compact,'CPU'
        try:
            import cupy as cp
            from cupyx.scipy.sparse import csr_matrix as gpu_csr
            require(cp.cuda.runtime.getDeviceCount()>=ls,"One CUDA device per local rank")
            cp.cuda.Device(lr).use();free_bytes,_=cp.cuda.runtime.memGetInfo()
            require(compact.data.nbytes*4+(n+len(ghost))*8*16<free_bytes*.75,"CUDA sparse memory budget")
            return cp,gpu_csr(compact),'CUDA:'+str(lr)
        except Exception as e:raise BackendUnavailableError("CUDA unavailable; no CPU fallback") from e
    xp,A,device_name=collective(comm,device);b=xp.asarray(b);d=xp.asarray(diagonal)
    def host(x: '_EDAAny') -> '_EDAAny':return np.ascontiguousarray(x if backend=='cpu' else xp.asnumpy(x))
    def mat(v: '_EDAAny') -> '_EDAAny':
        recv=[];send=[];req=[]
        for j in range(nr):
            if len(requests[j]):
                a=np.empty(len(requests[j]),float);recv.append(a);req.append(comm.Irecv(a,source=j,tag=55))
            if len(incoming[j]):
                a=host(v[incoming[j]]);send.append(a);req.append(comm.Isend(a,dest=j,tag=55))
        MPI.Request.Waitall(req)
        return A@xp.concatenate([v,xp.asarray(np.concatenate(recv))]) if recv else A@v
    def dot(a: '_EDAAny',b: '_EDAAny') -> '_EDAAny':return comm.allreduce(float(xp.sum(a*b)),op=MPI.SUM)
    def norm(a: '_EDAAny') -> '_EDAAny':return math.sqrt(max(dot(a,a),0.))
    comm.Barrier();t0=time.perf_counter();u=xp.zeros(n);r=b.copy();z=r/d;p=z.copy();rz=dot(r,z);scale=max(norm(b),1e-30);i=0
    while norm(r)>tol*scale and i<maxiter:
        ap=mat(p);den=dot(p,ap);require(den>0 and math.isfinite(den),"SPD curvature")
        a=rz/den;u+=a*p;r-=a*ap;z=r/d;new=dot(r,z);i+=1
        if new<=0:break
        p=z+new/rz*p;rz=new
    residual=norm(mat(u)-b)/scale;require(residual<=max(3*tol,1e-12),"Distributed FEM convergence")
    elapsed=comm.allreduce(time.perf_counter()-t0,op=MPI.MAX)
    out=Path(output);collective(comm,lambda:out.mkdir(parents=True,exist_ok=False) if rank==0 else None);comm.Barrier()
    def save() -> 'dict[_EDAAny, _EDAAny]':
        f=out/f'field_{rank:05}.npz';np.savez_compressed(f,field=host(u),node_ids=data['node_ids']);return dict(rank=rank,unknowns=n,ghosts=len(ghost),local_elements=part['local_elements'],file=f.name,sha256=digest(f),device=device_name)
    row=collective(comm,save);rows=comm.gather(row,root=0)
    if rank==0:
        result=dict(backend=backend,ranks=nr,unknowns=total,elements=doc['elements'],iterations=i,residual=residual,seconds=elapsed,partitions=rows)
        atomic_json(out/'manifest.json',result);return result
    return None

def main(argv: '_EDAAny'=None) -> '_EDAAny':
    from mpi4py import MPI
    a=argparse.ArgumentParser(description=__doc__);a.add_argument('partition',type=Path);a.add_argument('output',type=Path);a.add_argument('--backend',choices=['cpu','cuda'],default='cpu')
    v=a.parse_args(argv);comm=MPI.COMM_WORLD
    configure_logging()
    shared=comm.bcast(__import__("uuid").uuid4().hex if comm.rank==0 else None,root=0)
    with context(shared):return _main_run(v,comm)

def _main_run(v: '_EDAAny',comm: '_EDAAny') -> 'int':
    try:
        r=solve_partition(v.partition,v.output,comm,v.backend)
        if comm.rank==0:print(json.dumps(r,allow_nan=False))
    except Exception as e:
        if comm.rank==0:report_cli_error(e)
        return 1
    return 0
if __name__=='__main__':raise SystemExit(main())
