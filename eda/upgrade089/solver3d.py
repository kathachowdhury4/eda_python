"""3D sparse field solve, scalar absorbing guide and cohesive fracture benchmark."""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import cg,spsolve
from ..spec import require
def budgeted_poisson(nodes: '_EDAAny',tets: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny',memory_bytes: '_EDAAny',backend: 'str'='cpu',tolerance: 'float'=1e-9) -> 'dict[_EDAAny, _EDAAny]':
    from ..upgrade086.fem import Tetra
    require(memory_bytes>0 and backend in ('cpu','cuda') and 0<tolerance<1,"Solver policy")
    # Estimate assembly peak including topology, COO indices and factor buffers
    estimate=len(nodes)*160+len(tets)*1200;require(estimate<=memory_bytes,"Mesh exceeds conservative assembly budget")
    m=Tetra(nodes,tets);A=m.stiffness(conductivity);b=m.load(source)
    i=np.asarray(fixed,int);vals=np.asarray(values,float);require(len(i)>0 and len(set(i))==len(i) and len(i)==len(vals) and i.min()>=0 and i.max()<m.n,"Dirichlet data")
    free=np.setdiff1d(np.arange(m.n),i);u=np.zeros(m.n);u[i]=vals;iterations=0
    if len(free):
        S=A[free][:,free].tocsr();rhs=b[free]-A[free][:,i]@vals
        require(np.all(S.diagonal()>0),"Positive diagonal")
        def count(_: '_EDAAny') -> None:
            nonlocal iterations
            iterations+=1
        if backend=='cuda':
            import cupy as cp
            from cupyx.scipy.sparse import csr_matrix
            from cupyx.scipy.sparse.linalg import cg as gpu_cg
            device_free,_=cp.cuda.runtime.memGetInfo();need=S.data.nbytes+S.indices.nbytes+S.indptr.nbytes+rhs.nbytes*12
            require(need<=min(memory_bytes,device_free*.8),"CUDA memory budget")
            g=csr_matrix(S);d=cp.asarray(rhs);from cupyx.scipy.sparse import diags as gd
            x,info=gpu_cg(g,d,M=gd(1/g.diagonal()),rtol=tolerance,atol=0,maxiter=20000,callback=count);u[free]=cp.asnumpy(x)
        else:
            x,info=cg(S,rhs,M=diags(1/S.diagonal()),rtol=tolerance,atol=0,maxiter=20000,callback=count);u[free]=x
        residual=float(np.linalg.norm(S@u[free]-rhs)/max(np.linalg.norm(rhs),1e-30));require(info==0 and residual<=max(2*tolerance,1e-12),"Iterative convergence")
    else:residual=0.
    return dict(solution=u,residual=residual,iterations=iterations,estimated_assembly_bytes=estimate,backend=backend,cells=len(tets))
def absorbing_guide(frequency_hz: '_EDAAny',cutoff_hz: '_EDAAny',length: '_EDAAny',pml_length: '_EDAAny',points: 'int',strength: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Scalar longitudinal Helmholtz modal equation with complex stretching.
    Unit incident coefficient, reflected coefficient solved by Robin port.
    """
    require(frequency_hz>cutoff_hz>=0 and length>0 and pml_length>0 and type(points) is int and 20<=points<=20000 and strength>0,"Guide parameters")
    k=2*math.pi/299792458*math.sqrt(frequency_hz**2-cutoff_hz**2);z=np.linspace(0,length+pml_length,points);h=z[1]-z[0];require(k*h<.4,"Guide resolution")
    def stretch(x: '_EDAAny') -> '_EDAAny':return 1+1j*strength*np.maximum(0,(x-length)/pml_length)**3
    sf=stretch((z[:-1]+z[1:])/2);sc=stretch(z);a=1/sf
    main=np.zeros(points,complex);main[1:-1]=-(a[1:]+a[:-1])+k*k*h*h*sc[1:-1];theta=2*math.asin(k*h/2);main[0]=-np.exp(-1j*theta);main[-1]=1
    upper=a.copy();lower=a.copy();upper[0]=1;lower[-1]=0
    A=diags([lower,main,upper],[-1,0,1],format='csr');rhs=np.zeros(points,complex);rhs[0]=2j*math.sin(theta);x=spsolve(A,rhs)
    return dict(reflection=float(abs(x[0]-1)),residual=float(np.linalg.norm(A@x-rhs)/np.linalg.norm(rhs)),cells=points-1,scope="scalar modal PML; discrete outgoing modal port")
def cohesive_law(opening: '_EDAAny',stiffness: '_EDAAny',peak_traction: '_EDAAny',fracture_energy: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    """Bilinear opening traction, irreversible max-opening damage."""
    require(stiffness>0 and peak_traction>0 and fracture_energy>0,"Cohesive parameters")
    d0=peak_traction/stiffness;df=2*fracture_energy/peak_traction;require(df>d0,"Fracture energy too small")
    hist=0.;traction=[];damage=[]
    for d in opening:
        require(d>=0,"Opening");hist=max(hist,d);D=0. if hist<=d0 else 1. if hist>=df else df*(hist-d0)/(hist*(df-d0))
        traction.append((1-D)*stiffness*d);damage.append(D)
    return dict(traction=traction,damage=damage,critical_opening=df,onset_opening=d0)
