"""Independent explicit sparse reference for matrix-free 3D operator verification.
Reference assembly uses cell-by-cell face balance and direct sparse LU; no shared
operator, coefficient arrays, PCG iterations or saved expected results.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import spsolve
from ..spec import require
from .fv3d import solve,FACES

def direct_reference(shape: '_EDAAny',size: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',boundary: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(2<=min(shape) and math.prod(shape)<=16000,"Independent reference budget")
    nx,ny,nz=shape;h=[L/n for L,n in zip(size,shape)];V=math.prod(h);S=[V/v for v in h]
    K=np.array([np.broadcast_to(np.asarray(conductivity[a],float),shape) for a in ('x','y','z')]);Q=np.broadcast_to(np.asarray(source,float),shape)
    n=math.prod(shape);M=lil_matrix((n,n));b=np.zeros(n)
    def idx(x: '_EDAAny') -> '_EDAAny':return (x[0]*ny+x[1])*nz+x[2]
    for ijk in np.ndindex(*shape):
        j=idx(ijk);b[j]=Q[ijk]*V
        for axis in range(3):
            key=(axis,)+ijk;k=K[key]
            for side in (-1,1):
                p=list(ijk);p[axis]+=side
                if 0<=p[axis]<shape[axis]:
                    l=K[(axis,)+tuple(p)]
                    g=2*k*l/(k+l)*S[axis]/h[axis]
                    M[j,j]+=g;M[j,idx(p)]-=g
                else:
                    face=boundary[FACES[2*axis+int(side==1)]]
                    if face['kind']=='neumann':b[j]+=face['value']*S[axis]
                    else:
                        g=2*k/h[axis]
                        if face['kind']=='robin':g=g*face['coefficient']/(g+face['coefficient'])
                        g*=S[axis];M[j,j]+=g;b[j]+=g*face['value']
    A=M.tocsr();u=spsolve(A,b);require(np.isfinite(u).all(),"Independent sparse LU failed")
    return u.reshape(shape),float(np.linalg.norm(A@u-b)/max(np.linalg.norm(b),1e-30))

def compare(seed: 'int'=91,cases: 'int'=12) -> 'dict[_EDAAny, _EDAAny]':
    require(type(seed) is int and type(cases) is int and 1<=cases<=30,"Reference suite budget")
    rng=np.random.default_rng(seed);rows=[]
    for case in range(cases):
        shape=[4+case%4,5+case%3,6+case%2];size=[.7,1.1,1.3]
        K={a:np.exp(rng.uniform(-2,3,shape)).tolist() for a in ('x','y','z')}
        Q=rng.uniform(-.5,5,shape).tolist();boundary={
            'xmin':{'kind':'dirichlet','value':1.},
            'xmax':{'kind':'robin','value':3.,'coefficient':.7+case*.2},
            'ymin':{'kind':'neumann','value':.15},
            'ymax':{'kind':'neumann','value':-.11},
            'zmin':{'kind':'dirichlet','value':2.},
            'zmax':{'kind':'robin','value':1.8,'coefficient':4.}}
        ref,res=direct_reference(shape,size,K,Q,boundary)
        r=solve(shape,size,K,Q,boundary,60_000_000,tolerance=1e-11)
        e=float(np.linalg.norm(np.asarray(r['field'])-ref)/max(np.linalg.norm(ref),1e-30))
        rows.append(dict(case=case,shape=shape,cells=math.prod(shape),relative_error=e,grade=100*(1-e),direct_residual=res,pcg_residual=r['history'][-1]['residual'],conservation=r['history'][-1]['relative_balance']))
    return dict(cases=cases,minimum_grade=min(x['grade'] for x in rows),maximum_relative_error=max(x['relative_error'] for x in rows),rows=rows,scope="Separate assembled sparse-LU verification of heterogeneous diagonal-anisotropic Cartesian operator; no physical laboratory measurement")
