"""Curved quadratic tetra diagnostics and nonuniform rectilinear tetra mesher."""
from typing import Any as _EDAAny
import itertools
import numpy as np
from ..spec import require
from ..upgrade086.fem import Tetra
from ..reuse_cfd.fv3d.mesh import box_tets

def graded_tets(axes: 'list[_EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    require(type(axes) is list and len(axes)==3,"Three mesh axes")
    a=[np.asarray(x,float) for x in axes]
    require(all(x.ndim==1 and 2<=len(x)<=100 and np.isfinite(x).all() and np.all(np.diff(x)>0) for x in a),"Increasing graded axes")
    counts=[len(x)-1 for x in a];require(np.prod(counts)<=40000,"Graded cell budget")
    v,t=box_tets(tuple(counts),tuple(float(n) for n in counts))
    # Integer Cartesian coordinates produced by box_tets; map to explicit coordinates.
    ij=np.rint(v).astype(int);require(np.max(abs(v-ij))<1e-9,"Unexpected structured topology")
    v=np.stack([a[i][ij[:,i]] for i in range(3)],axis=1);m=Tetra(v,t)
    return dict(nodes=v.tolist(),tets=t.tolist(),volume=float(m.vol.sum()),minimum_cell_volume=float(m.vol.min()),maximum_cell_volume=float(m.vol.max()),scope="conforming tetra topology on explicitly graded Cartesian axes")

def quadratic_jacobians(nodes: '_EDAAny',tets10: '_EDAAny',samples: 'int'=6) -> 'dict[_EDAAny, _EDAAny]':
    """10-node isoparametric tetra, edge order 01,02,03,12,13,23.
    Sample Jacobian at lattice of barycentric coordinates; reports sampled
    inversion, not a mathematical proof of positivity everywhere.
    """
    x=np.asarray(nodes,float);t=np.asarray(tets10);require(x.ndim==2 and x.shape[1]==3 and np.isfinite(x).all() and t.ndim==2 and t.shape[1]==10 and t.dtype.kind in 'iu' and t.min()>=0 and t.max()<len(x) and len(t)<=10000 and type(samples) is int and 2<=samples<=12,"Quadratic tetra input")
    L=np.asarray([[i,j,k,samples-i-j-k] for i in range(samples+1) for j in range(samples-i+1) for k in range(samples-i-j+1)],float)/samples
    g=np.asarray([[-1,-1,-1],[1,0,0],[0,1,0],[0,0,1]],float);pairs=list(itertools.combinations(range(4),2))
    grad=np.concatenate([(4*L-1)[:,:,None]*g[None,:,:],np.stack([4*(L[:,i,None]*g[j]+L[:,j,None]*g[i]) for i,j in pairs],axis=1)],axis=1)
    J=np.einsum('eic,qid->eqcd',x[t],grad);det=np.linalg.det(J)
    # Vertex order must be positive. An inverted sampled Jacobian fails.
    return dict(minimum=det.min(1).tolist(),maximum=det.max(1).tolist(),sample_count=len(L),inverted_elements=np.flatnonzero(np.any(det<=0,axis=1)).tolist(),scope="sampled curved element Jacobian, not certified global injectivity")
