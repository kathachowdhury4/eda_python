"""Second-order first-family tetrahedral edge space (20 DOFs per tetra).
Two oriented edge moments per edge and two face moments per globally
oriented face. Tangential trace matches across shared faces.
Degree-four tetra quadrature. PEC boundary removes both edge and face DOFs.
"""
from typing import Any as _EDAAny
import itertools,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from ..spec import require
from .emfem import EdgeFEM,C0,MU0,box_tets
q=[[.25]*4];w=[-.0789333333333333]
for i in range(4):
 z=[1/14]*4;z[i]=11/14;q.append(z);w.append(.0457333333333333)
for i,j in itertools.combinations(range(4),2):
 z=[.1005964238332008]*4;z[i]=z[j]=.3994035761667992;q.append(z);w.append(.1493333333333333)
Q=np.asarray(q);W=np.asarray(w)
class EdgeFEM2:
    def __init__(self: 'EdgeFEM2',nodes: '_EDAAny',tets: '_EDAAny') -> None:
        base=EdgeFEM(nodes,tets);self.nodes=base.nodes;self.tets=base.tets;self.mesh=base.mesh;self.V=base.V;self.grad=base.grad;self.boundary=base.boundary;self.points=np.einsum("qa,eac->eqc",Q,self.nodes[self.tets])
        ne=len(base.edges);self.edges=base.edges;faces=base.faces;nf=len(faces);face_lookup={tuple(x):i for i,x in enumerate(faces)}
        self.ndof=2*ne+2*nf;nt=len(tets);self.ids=np.empty((nt,20),int);self.N=np.empty((nt,len(Q),20,3));self.curl=np.empty_like(self.N)
        for e,tet in enumerate(self.tets):
            local={v:i for i,v in enumerate(tet)}
            def add(k: '_EDAAny',a: '_EDAAny',b: '_EDAAny',factor: '_EDAAny',dof: '_EDAAny') -> None:
                la,lb,lc=local[a],local[b],local[factor]
                ga,gb,gc=self.grad[e,[la,lb,lc]]
                N=Q[:,la,None]*gb-Q[:,lb,None]*ga
                self.N[e,:,k]=Q[:,lc,None]*N
                self.curl[e,:,k]=np.cross(gc,N)+2*Q[:,lc,None]*np.cross(ga,gb)
                self.ids[e,k]=dof
            k=0
            for a,b in itertools.combinations(sorted(tet),2):
                ix=base.edge_lookup[a,b];add(k,a,b,a,2*ix);add(k+1,a,b,b,2*ix+1);k+=2
            for a,b,c in itertools.combinations(sorted(tet),3):
                ix=2*ne+2*face_lookup[a,b,c];add(k,a,b,c,ix);add(k+1,a,c,b,ix+1);k+=2
        self.rows=np.repeat(self.ids,20,axis=1).ravel();self.cols=np.tile(self.ids,(1,20)).ravel()
        self.mass=np.einsum("eqic,eqjc,q,e->eij",self.N,self.N,W,self.V,optimize=True);self.stiff=np.einsum("eqic,eqjc,q,e->eij",self.curl,self.curl,W,self.V,optimize=True)
        boundary_edges={base.edge_lookup[tuple(sorted((a,b)))] for face in base.boundary for a,b in itertools.combinations(face,2)}
        boundary_faces={face_lookup[tuple(f)] for f in base.boundary}
        fixed=[2*i+j for i in boundary_edges for j in (0,1)]+[2*ne+2*i+j for i in boundary_faces for j in (0,1)]
        self.free=np.setdiff1d(np.arange(self.ndof),fixed)
    def solve(self: 'EdgeFEM2',frequency_Hz: '_EDAAny',epsilon_r: '_EDAAny',sigma_S_m: '_EDAAny',source: '_EDAAny',boundary: 'str'="pec") -> 'dict[str, _EDAAny]':
        require(boundary=="pec","Second-order edge space currently PEC only")
        w=2*math.pi*frequency_Hz;k=w/C0;er=np.broadcast_to(np.asarray(epsilon_r,float),self.V.shape);sig=np.broadcast_to(np.asarray(sigma_S_m,float),self.V.shape)
        require(w>0 and np.all(er>0) and np.all(sig>=0),"Material")
        A=sparse.coo_matrix(((self.stiff-(k*k*er+1j*w*MU0*sig)[:,None,None]*self.mass).ravel(),(self.rows,self.cols)),shape=(self.ndof,self.ndof)).tocsr()
        j=np.asarray(source(self.points),complex);require(j.shape==self.points.shape and np.isfinite(j).all(),"Source")
        rhs=np.zeros(self.ndof,complex);np.add.at(rhs,self.ids.ravel(),(1j*w*MU0*np.einsum("eqic,eqc,q,e->ei",self.N,j,W,self.V,optimize=True)).ravel())
        u=np.zeros(self.ndof,complex);u[self.free]=spsolve(A[self.free][:,self.free],rhs[self.free])
        resid=float(np.linalg.norm((A@u-rhs)[self.free])/max(np.linalg.norm(rhs[self.free]),1e-30));require(np.isfinite(u).all() and resid<1e-7,"Edge solve residual")
        E=np.einsum("eqic,ei->eqc",self.N,u[self.ids]);H=np.einsum("eqic,ei->eqc",self.curl,u[self.ids])/(1j*w*MU0)
        Q=.5*sig*np.einsum("eq,q->e",np.sum(abs(E)**2,axis=2),W)
        return {"E_quad":E,"E_cell":np.einsum("eqc,q->ec",E,W),"H_cell":np.einsum("eqc,q->ec",H,W),"loss_W_m3":Q,"residual":resid,"dofs":len(self.free),"source_power_W":float(-.5*np.einsum("eq,q,e->",np.real(np.einsum("eqc,eqc->eq",np.conj(E),j)),W,self.V)),"loss_W":float(Q@self.V)}
def cavity(n: '_EDAAny') -> 'dict[str, _EDAAny]':
    L=np.array([1.,.8,.7]);nodes,tets=box_tets((n,n,n),tuple(L));f=EdgeFEM2(nodes,tets);frequency=2e8;w=2*math.pi*frequency;er=2.;sig=.03;eigen=(math.pi/L[0])**2+(math.pi/L[2])**2
    def exact(p: '_EDAAny') -> '_EDAAny':
        z=np.zeros(p.shape,complex);z[:,:,1]=np.sin(math.pi*p[:,:,0]/L[0])*np.sin(math.pi*p[:,:,2]/L[2]);return z
    r=f.solve(frequency,er,sig,lambda p:(eigen-(w/C0)**2*er-1j*w*MU0*sig)/(1j*w*MU0)*exact(p));ref=exact(f.points)
    norm=lambda v:np.einsum("eq,q,e->",np.sum(abs(v)**2,axis=2),W,f.V)
    error=math.sqrt(float(norm(r["E_quad"]-ref)/norm(ref)))
    return {"n":n,"cells":len(tets),"total_dofs":f.ndof,"free_dofs":r["dofs"],"relative_field_L2_error":error,"grade":100*(1-error),"power_balance":abs(r["source_power_W"]-r["loss_W"])/r["loss_W"],"linear_residual":r["residual"]}
