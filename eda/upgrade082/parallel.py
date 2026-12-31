"""Explicit CPU/MPI/CUDA solver selection; no silent fallback or GPU claim."""
from typing import Any as _EDAAny
import json,os,subprocess,tempfile,shutil
from pathlib import Path
import numpy as np
from scipy.sparse.linalg import cg
from ..spec import require
def solve(A: '_EDAAny',b: '_EDAAny',backend: 'str'="cpu",ranks: 'int'=2,tol: 'float'=1e-9,maxiter: 'int'=3000) -> 'tuple[_EDAAny, ...]':
    A=A.tocsr().astype(float);A.sum_duplicates();A.sort_indices();b=np.asarray(b,float);n=len(b)
    require(A.shape==(n,n) and n>0 and np.isfinite(A.data).all() and np.isfinite(b).all() and np.all(A.diagonal()>0),"SPD solve input")
    diff=A-A.T;require(not diff.nnz or np.max(abs(diff.data))<=1e-12*max(1.,np.max(abs(A.data))),"Symmetric operator")
    require(backend in ("cpu","mpi","cuda") and 0<tol<=1e-3 and 1<=ranks<=16,"Solver selection")
    if backend=="mpi":
        require(shutil.which("mpicc") and shutil.which("mpirun") and ranks<=n,"MPI runtime missing or rank count")
        with tempfile.TemporaryDirectory() as tmp:
            d=Path(tmp);exe=d/"mpi_cg";f=d/"system.bin";out=d/"solution.bin"
            src=str(Path(__file__).with_name("mpi_cg.c"))
            compile_result=subprocess.run(["mpicc","-O3",src,"-lm","-o",str(exe)],capture_output=True,text=True,timeout=30)
            if compile_result.returncode:
                version=subprocess.run(["mpirun","--version"],capture_output=True,text=True,check=True).stdout
                require("Open MPI" in version and "5.0." in version,"MPI development headers missing; unsupported ABI")
                import ctypes
                lib=ctypes.CDLL("libmpi.so.40")
                for name in ("ompi_mpi_comm_world","ompi_mpi_double","ompi_mpi_op_sum"):ctypes.c_char.in_dll(lib,name)
                subprocess.run(["cc","-O3",src,"-l:libmpi.so.40","-lm","-o",str(exe)],check=True,capture_output=True,timeout=30)
            with f.open("wb") as h:
                for arr in (np.array([n,A.nnz],dtype="<i8"),A.indptr.astype("<i8"),A.indices.astype("<i8"),A.data.astype("<f8"),b.astype("<f8")):h.write(arr.tobytes())
            cmd=["mpirun","--oversubscribe","-np",str(ranks),str(exe),str(f),str(out),str(tol),str(maxiter)]
            result=subprocess.run(cmd,capture_output=True,text=True,timeout=180,check=True)
            x=np.fromfile(out,dtype="<f8");stats=json.loads(result.stdout.strip().splitlines()[-1])
    elif backend=="cuda":
        import cupy as cp
        import cupyx.scipy.sparse as cs
        import cupyx.scipy.sparse.linalg as cl
        require(cp.cuda.runtime.getDeviceCount()>0,"No CUDA device")
        G=cs.csr_matrix(A);y=cp.asarray(b);z,info=cl.cg(G,y,tol=tol,maxiter=maxiter)
        require(info==0,"CUDA CG convergence");x=cp.asnumpy(z);stats={"device":int(cp.cuda.Device().id)}
    else:
        calls=0
        def cb(_: '_EDAAny') -> None:
            nonlocal calls
            calls+=1
        x,info=cg(A,b,rtol=tol,atol=0,maxiter=maxiter,callback=cb);require(info==0,"CPU CG convergence");stats={"iterations":calls}
    residual=float(np.linalg.norm(A@x-b)/max(np.linalg.norm(b),1e-30))
    require(x.shape==b.shape and np.isfinite(x).all() and residual<=max(2*tol,1e-13),"Independent true residual gate")
    return x,{"backend":backend,"true_relative_residual":residual,**stats}
