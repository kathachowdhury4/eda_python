"""Isoparametric P1/P2 tetrahedral FEM: anisotropic diffusion and nonlinear
reaction, exact Newton tangent, line search, quadrature-level Jacobian audit.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,cg
from ..spec import require

def quadrature(reference: '_EDAAny',order: 'int'=4) -> 'tuple[_EDAAny, ...]':
    ref=np.asarray(reference,float);require(ref.shape in ((4,3),(10,3)),"Tetra reference nodes")
    require(np.allclose(ref[:4],[[0,0,0],[1,0,0],[0,1,0],[0,0,1]]),"Unsupported reference tetra")
    z,w=np.polynomial.legendre.leggauss(order);z=(z+1)/2;w=w/2
    a,b,c=np.meshgrid(z,z,z,indexing='ij');wa,wb,wc=np.meshgrid(w,w,w,indexing='ij')
    r=np.stack([a,(1-a)*b,(1-a)*(1-b)*c],axis=-1).reshape(-1,3)
    W=(wa*wb*wc*(1-a)**2*(1-b)).ravel()
    L=np.column_stack([1-r.sum(1),r]);g=np.array([[-1.,-1.,-1.],[1,0,0],[0,1,0],[0,0,1]])
    if len(ref)==4:return L,np.broadcast_to(g,(len(W),4,3)),W
    N=np.empty((len(W),10));dN=np.empty((len(W),10,3));N[:,:4]=L*(2*L-1);dN[:,:4]=(4*L-1)[...,None]*g
    for k,p in enumerate(ref[4:],4):
        distance=np.linalg.norm((ref[:4,None,:]+ref[None,:4,:])/2-p,axis=-1);i,j=np.unravel_index(distance.argmin(),distance.shape)
        require(i!=j and distance[i,j]<1e-10,"Unsupported quadratic edge ordering")
        N[:,k]=4*L[:,i]*L[:,j];dN[:,k]=4*(L[:,i,None]*g[j]+L[:,j,None]*g[i])
    return N,dN,W

def geom(x: '_EDAAny',N: '_EDAAny',dN: '_EDAAny',W: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    J=np.einsum('eni,qnj->eqij',x,dN,optimize=True);det=np.linalg.det(J)
    require(np.isfinite(det).all() and (det>0).all(),"Nonpositive isoparametric Jacobian")
    scale=np.max(np.linalg.norm(x[:,1:4]-x[:,:1],axis=2),axis=1)
    require((det>1e-12*scale[:,None]**3).all(),"Sliver or inverted curved tetrahedron")
    return det*W,np.einsum('qni,eqij->eqnj',dN,np.linalg.inv(J),optimize=True)

def measure(x: '_EDAAny',t: '_EDAAny',ref: '_EDAAny',materials: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    N,dN,W=quadrature(ref);vol={};minjac=float('inf')
    for i in range(0,len(t),256):
        p=x[t[i:i+256]];J=np.einsum('eni,qnj->eqij',p,dN,optimize=True);det=np.linalg.det(J)
        require(np.isfinite(det).all() and (det>0).all(),"Invalid CAD mesh curved Jacobian")
        minjac=min(minjac,float(det.min()));v=det@W;m=materials[i:i+256]
        for k in np.unique(m):vol[str(k)]=vol.get(str(k),0.)+float(v[m==k].sum())
    return dict(material_volume_m3=vol,minimum_sampled_jacobian=minjac)

def boundary_nodes(t: '_EDAAny',ref: '_EDAAny',boundary: '_EDAAny') -> '_EDAAny':
    keys={tuple(sorted(row)) for row in np.asarray(boundary)};nodes=set()
    edge=[]
    for p in np.asarray(ref)[4:]:
        d=np.linalg.norm((np.asarray(ref)[:4,None,:]+np.asarray(ref)[None,:4,:])/2-p,axis=-1);edge.append(np.unravel_index(d.argmin(),d.shape))
    for row in t:
        for missing in range(4):
            face=[j for j in range(4) if j!=missing]
            if tuple(sorted(row[face])) in keys:
                nodes.update(row[face]);nodes.update(row[4+k] for k,(i,j) in enumerate(edge) if i in face and j in face)
    return np.array(sorted(nodes),dtype=int)

def _load(source: 'float | int',points: '_EDAAny') -> '_EDAAny':
    if isinstance(source,dict):
        require(set(source)=={'terms'} and type(source['terms']) is list and len(source['terms'])<=64,"Polynomial source")
        q=np.zeros(points.shape[:-1])
        for term in source['terms']:
            require(type(term) is list and len(term)==4 and all(type(j) is int and 0<=j<=8 for j in term[:3]) and type(term[3]) in (int,float) and math.isfinite(term[3]),"Source monomial")
            q+=term[3]*np.prod(points**np.asarray(term[:3]),axis=-1)
        return q
    require(type(source) in (int,float) and math.isfinite(source),"Source density")
    return np.full(points.shape[:-1],source)

def material_tensors(materials: '_EDAAny',conductivity: 'dict[_EDAAny, _EDAAny]') -> 'dict[_EDAAny, _EDAAny]':
    require(type(conductivity) is dict and set(conductivity)=={str(k) for k in np.unique(materials)},"Every material tensor required")
    mats={}
    for k,v in conductivity.items():
        a=np.asarray(v,float);a=np.eye(3)*a if a.ndim==0 else a
        require(a.shape==(3,3) and np.isfinite(a).all() and np.allclose(a,a.T,rtol=1e-12,atol=0) and np.linalg.eigvalsh(a).min()>0,"SPD material tensor")
        mats[k]=a
    return mats

def select_dirichlet(nodes: '_EDAAny',tets: '_EDAAny',ref: '_EDAAny',boundary_faces: '_EDAAny',boundary: 'dict[_EDAAny, _EDAAny]') -> 'tuple[_EDAAny, ...]':
    x=np.asarray(nodes,float);t=np.asarray(tets,int);ext=boundary_nodes(t,ref,boundary_faces)
    require(type(boundary) is dict and boundary.get('kind') in ('polynomial','opposite_faces'),"Boundary selector")
    if boundary['kind']=='polynomial':
        require(set(boundary)=={'kind','terms'},"Polynomial boundary")
        fixed=ext;values=_load({'terms':boundary['terms']},x[fixed])
    else:
        require(set(boundary)=={'kind','axis','minimum','maximum'} and type(boundary['axis']) is int and boundary['axis'] in (0,1,2),"Opposite face boundary")
        a=boundary['axis'];lo=x[:,a].min();hi=x[:,a].max();eps=(hi-lo)*1e-9
        low=ext[abs(x[ext,a]-lo)<=eps];high=ext[abs(x[ext,a]-hi)<=eps]
        require(len(low)>0 and len(high)>0 and hi>lo,"Opposite boundary faces")
        fixed=np.r_[low,high];values=np.r_[np.full(len(low),boundary['minimum']),np.full(len(high),boundary['maximum'])]
    require(len(fixed)>0 and len(np.unique(fixed))==len(fixed) and np.isfinite(values).all(),"Dirichlet nodes")
    return fixed,values

@_eda_instrument("upgrade093.fem.solve")
def solve(nodes: '_EDAAny',tets: '_EDAAny',reference_nodes: '_EDAAny',materials: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny',reaction: 'float | int'=0.,tolerance: 'float'=1e-9,max_iter: 'int'=40,return_field: 'bool'=True) -> 'dict[_EDAAny, _EDAAny]':
    x=np.asarray(nodes,float);t=np.asarray(tets);ref=np.asarray(reference_nodes,float);m=np.asarray(materials)
    require(x.ndim==2 and x.shape[1]==3 and 4<=len(x)<=200000 and np.isfinite(x).all(),"Node budget")
    require(t.ndim==2 and t.shape[1]==len(ref) and t.dtype.kind in 'iu' and 1<=len(t)<=150000 and t.min()>=0 and t.max()<len(x) and m.shape==(len(t),),"Element budget")
    require(len(np.unique(t))==len(x) and len(np.unique(np.sort(t[:,:4],axis=1),axis=0))==len(t),"Invalid connectivity")
    require(type(reaction) in (float,int) and math.isfinite(reaction) and reaction>=0 and 0<tolerance<.01 and type(max_iter) is int and 1<=max_iter<=100,"Nonlinear solver controls")
    mats=material_tensors(m,conductivity)
    f=np.asarray(fixed);v=np.asarray(values,float);require(f.dtype.kind in 'iu' and f.ndim==1 and len(f)>0 and len(np.unique(f))==len(f) and f.min()>=0 and f.max()<len(x) and v.shape==f.shape and np.isfinite(v).all(),"Dirichlet conditions")
    free=np.setdiff1d(np.arange(len(x)),f);N,dN,W=quadrature(ref);n=len(x);nd=t.shape[1]
    K=coo_matrix((n,n)).tocsr();b=np.zeros(n)
    # Chunked local assembly, bounded quadrature workspace.
    def assemble(u: '_EDAAny'=None,tangent: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        R=np.zeros(n);A=coo_matrix((n,n)).tocsr()
        for i in range(0,len(t),256):
            e=t[i:i+256];p=x[e];weight,grad=geom(p,N,dN,W)
            if u is None:
                tensor=np.array([mats[str(z)] for z in m[i:i+len(e)]])
                local=np.einsum('eqic,ecd,eqjd,eq->eij',grad,tensor,grad,weight,optimize=True)
                points=np.einsum('qn,eni->eqi',N,p);q=_load(source,points)
                load=np.einsum('qn,eq,eq->en',N,q,weight,optimize=True)
            else:
                uq=u[e]@N.T;load=np.einsum('qn,eq,eq->en',N,reaction*uq**3,weight,optimize=True)
                local=np.einsum('qi,qj,eq->eij',N,N,3*reaction*uq**2*weight,optimize=True) if tangent else None
            np.add.at(R,e.ravel(),load.ravel())
            if local is not None:
                A+=coo_matrix((local.ravel(),(np.repeat(e,nd,axis=1).ravel(),np.tile(e,(1,nd)).ravel())),shape=(n,n)).tocsr()
        return A,R
    K,b=assemble()
    u=np.zeros(n);u[f]=v
    def residual(u: '_EDAAny',with_jac: 'bool'=False) -> 'tuple[_EDAAny, ...]':
        if reaction:
            A,r=assemble(u,with_jac);return K@u-b+r,K+A if with_jac else None
        return K@u-b,K if with_jac else None
    r,J=residual(u,True);scale=max(np.linalg.norm(r[free]),np.linalg.norm(b[free]),1e-30);hist=[]
    for i in range(max_iter+1):
        norm=float(np.linalg.norm(r[free])/scale);hist.append(norm)
        if norm<=tolerance:break
        require(i<max_iter,"Newton convergence budget")
        A=J[free][:,free];rhs=-r[free];require((A.diagonal()>0).all(),"Nonpositive matrix diagonal")
        if len(free)<12000:d=spsolve(A,rhs)
        else:
            d,info=cg(A,rhs,M=diags(1/A.diagonal()),rtol=min(tolerance*.1,1e-10),atol=0,maxiter=10000);require(info==0,"Linearized CG convergence")
        require(np.isfinite(d).all(),"Nonfinite Newton step")
        a=1.;base=np.linalg.norm(r[free])
        for _ in range(30):
            candidate=u.copy();candidate[free]+=a*d;rn,_=residual(candidate)
            if np.linalg.norm(rn[free])<=(1-1e-4*a)*base:break
            a*=.5
        else:raise ValueError("Newton line search failed")
        u=candidate;r,J=residual(u,True)
    require(np.isfinite(u).all(),"Nonfinite FEM field")
    return dict(nodes=n,elements=len(t),order=1 if nd==4 else 2,iterations=len(hist)-1,residual_history=hist,minimum=float(u.min()),maximum=float(u.max()),reaction_boundary=float(r[f].sum()),field=u.tolist() if return_field else None,scope="Isoparametric tetrahedral diffusion/reaction; sampled Jacobian audit, not exhaustive element certification")
