"""3D first-order Nedelec edge-element Maxwell FEM, complex dielectric
conductivity, PEC/first-order impedance boundaries and RF loss to thermal FEM.
E uses e^{-i omega t}. No gradient spurious nodal vector basis.
"""
from typing import Any as _EDAAny
import itertools,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from ..spec import require
from ..reuse_cfd.fv3d.mesh import FVMesh,box_tets,_FACES
C0=299792458.;MU0=4e-7*math.pi;EPS0=1/(MU0*C0*C0)
EDGES=np.array(list(itertools.combinations(range(4),2)))
# Four-point symmetric tetra quadrature, degree 2.
qa=.5854101966249685;qb=.1381966011250105
QUAD=np.full((4,4),qb);np.fill_diagonal(QUAD,qa)
class EdgeFEM:
    def __init__(self: 'EdgeFEM',nodes: '_EDAAny',tets: '_EDAAny') -> None:
        self.nodes=np.asarray(nodes,float);raw=np.asarray(tets)
        require(self.nodes.ndim==2 and self.nodes.shape[1]==3 and np.isfinite(self.nodes).all() and raw.dtype.kind in "iu" and raw.ndim==2 and raw.shape[1]==4 and 1<=len(raw)<=60000 and raw.min()>=0 and raw.max()<len(self.nodes),"Edge FEM mesh")
        self.tets=raw.astype(int);require(len(np.unique(np.sort(self.tets,axis=1),axis=0))==len(self.tets),"Duplicate tetra")
        self.mesh=FVMesh.from_tets(self.nodes,self.tets,lambda _: "boundary");self.V=self.mesh.V
        v=self.nodes[self.tets];matrix=np.concatenate([np.ones((len(v),4,1)),v-v[:,:1]],axis=2)
        self.grad=np.linalg.inv(matrix)[:,1:,:].transpose(0,2,1)
        directed=self.tets[:,EDGES];sign=np.where(directed[:,:,0]<directed[:,:,1],1.,-1.)
        self.edges,idx=np.unique(np.sort(directed,axis=2).reshape(-1,2),axis=0,return_inverse=True);self.edge_ids=idx.reshape(-1,6);self.sign=sign
        a,b=EDGES.T;ga=self.grad[:,a];gb=self.grad[:,b]
        self.N=(QUAD[None,:,a,None]*gb[:,None]-QUAD[None,:,b,None]*ga[:,None])*sign[:,None,:,None]
        self.curl=2*np.cross(ga,gb)*sign[:,:,None]
        self.mass=np.einsum("eqic,eqjc,e->eij",self.N,self.N,self.V/4)
        self.stiff=np.einsum("eic,ejc,e->eij",self.curl,self.curl,self.V)
        self.points=np.einsum("qa,eac->eqc",QUAD,v)
        self.rows=np.repeat(self.edge_ids,6,axis=1).ravel();self.cols=np.tile(self.edge_ids,(1,6)).ravel()
        self.faces,counts=np.unique(np.vstack([np.sort(self.tets[:,list(f)],axis=1) for f in _FACES]),axis=0,return_counts=True)
        self.boundary=self.faces[counts==1];self.boundary_owners=self.mesh.owner[counts==1]
        self.edge_lookup={tuple(x):i for i,x in enumerate(self.edges)}
    def assemble(self: 'EdgeFEM',a: '_EDAAny') -> '_EDAAny':
        n=len(self.edges);return sparse.coo_matrix((a.ravel(),(self.rows,self.cols)),shape=(n,n)).tocsr()
    def solve(self: 'EdgeFEM',frequency_Hz: '_EDAAny',epsilon_r: '_EDAAny',sigma_S_m: '_EDAAny',source: '_EDAAny',boundary: 'str'="pec") -> 'dict[str, _EDAAny]':
        w=2*math.pi*frequency_Hz;k=w/C0;er=np.broadcast_to(np.asarray(epsilon_r,float),self.V.shape);sig=np.broadcast_to(np.asarray(sigma_S_m,float),self.V.shape)
        require(frequency_Hz>0 and np.all(er>0) and np.all(sig>=0) and np.isfinite(er).all() and np.isfinite(sig).all(),"Material/frequency")
        A=self.assemble(self.stiff-(k*k*er+1j*w*MU0*sig)[:,None,None]*self.mass)
        j=np.asarray(source(self.points),complex);require(j.shape==self.points.shape and np.isfinite(j).all(),"Source current density")
        rhs=np.zeros(len(self.edges),complex);np.add.at(rhs,self.edge_ids.ravel(),(1j*w*MU0*np.einsum("eqic,eqc,e->ei",self.N,j,self.V/4)).ravel())
        require(boundary in ("pec","impedance"),"Boundary type")
        if boundary=="pec":
            bc=np.unique([self.edge_lookup[tuple(sorted((a,b)))] for face in self.boundary for a,b in itertools.combinations(face,2)])
        else:
            # First-order Silver-Muller impedance approximation; tangential trace
            # mass assembled exactly by a degree-2 triangle rule.
            bc=np.array([],int);r=[];c=[];vals=[];bary=np.array([[2/3,1/6,1/6],[1/6,2/3,1/6],[1/6,1/6,2/3]])
            for face,owner in zip(self.boundary,self.boundary_owners):
                p=self.nodes[face];cross=np.cross(p[1]-p[0],p[2]-p[0]);area=np.linalg.norm(cross)/2;normal=cross/(2*area)
                local=[int(np.where(self.tets[owner]==v)[0][0]) for v in face];lam=np.zeros((3,4));lam[:,local]=bary
                a,b=EDGES.T;N=(lam[:,a,None]*self.grad[owner,b]-lam[:,b,None]*self.grad[owner,a])*self.sign[owner,:,None]
                N-=np.einsum("qic,c->qi",N,normal)[:,:,None]*normal
                M=np.einsum("qic,qjc->ij",N,N)*area/3
                ids=self.edge_ids[owner];r.extend(np.repeat(ids,6));c.extend(np.tile(ids,6));vals.extend((-1j*k*math.sqrt(er[owner])*M).ravel())
            A=A+sparse.coo_matrix((vals,(r,c)),shape=A.shape).tocsr()
        free=np.setdiff1d(np.arange(len(self.edges)),bc);require(len(free)>0,"No unconstrained field edges")
        u=np.zeros(len(self.edges),complex);u[free]=spsolve(A[free][:,free],rhs[free])
        residual=np.linalg.norm((A@u-rhs)[free])/max(np.linalg.norm(rhs[free]),1e-30)
        require(np.isfinite(u).all() and residual<1e-7,"Maxwell solve residual")
        E=np.einsum("eqic,ei->eqc",self.N,u[self.edge_ids]);curl=np.einsum("eic,ei->ec",self.curl,u[self.edge_ids]);H=curl/(1j*w*MU0)
        q=.5*sig*np.mean(np.sum(abs(E)**2,axis=2),axis=1)
        return {"edge_values":u,"E_quad":E,"E_cell":E.mean(1),"H_cell":H,"loss_W_m3":q,"residual":float(residual),"dofs":len(free),"source_power_W":float(-.5*np.sum(np.real(np.einsum("eqc,eqc->eq",np.conj(E),j))*self.V[:,None]/4)),"loss_W":float(q@self.V)}
    def thermal(self: 'EdgeFEM',loss: '_EDAAny',conductivity: '_EDAAny',capacity: '_EDAAny',duration: '_EDAAny',steps: 'int',ambient: 'float'=293.15) -> 'tuple[_EDAAny, ...]':
        require(conductivity>0 and capacity>0 and duration>0 and type(steps) is int and 1<=steps<=200,"Thermal parameters")
        n=len(self.nodes);t=self.tets;r=np.repeat(t,4,axis=1).ravel();c=np.tile(t,(1,4)).ravel()
        K=sparse.coo_matrix((np.einsum("eic,ejc,e->eij",self.grad,self.grad,self.V*conductivity).ravel(),(r,c)),shape=(n,n)).tocsr()
        C=np.zeros(n);Q=np.zeros(n);np.add.at(C,t.ravel(),np.repeat(self.V*capacity/4,4));np.add.at(Q,t.ravel(),np.repeat(self.V*loss/4,4))
        bc=np.unique(self.boundary);free=np.setdiff1d(np.arange(n),bc);T=np.zeros(n);dt=duration/steps;A=K+sparse.diags(C/dt);history=[]
        require(len(free)>0,"No unconstrained thermal nodes")
        for i in range(steps):
            old=T.copy();T[free]=spsolve(A[free][:,free],(Q+C/dt*old)[free])
            residual=K@T+C/dt*(T-old)-Q;removed=-float(residual[bc].sum());stored=float(C@(T-old)/dt);supply=float(Q.sum())
            balance=abs(stored+removed-supply)/max(abs(supply),1e-30)
            require(np.isfinite(T).all() and balance<1e-7,"RF-thermal energy balance")
            history.append({"time_s":(i+1)*dt,"maximum_K":float((T+ambient).max()),"heat_balance":balance,"stored_W":stored,"boundary_W":removed,"loss_W":supply})
        return T+ambient,history

def cavity(n: 'int'=5,frequency_Hz: 'float'=2e8) -> 'dict[str, _EDAAny]':
    L=np.array([1.,.8,.7]);nodes,tets=box_tets((n,n,n),tuple(L));fem=EdgeFEM(nodes,tets);w=2*math.pi*frequency_Hz;er=2.;sig=.03
    eigen=(math.pi/L[0])**2+(math.pi/L[2])**2
    def exact(points: '_EDAAny') -> '_EDAAny':
        E=np.zeros(points.shape,dtype=complex);E[:,:,1]=np.sin(math.pi*points[:,:,0]/L[0])*np.sin(math.pi*points[:,:,2]/L[2]);return E
    def current(p: '_EDAAny') -> '_EDAAny':return (eigen-(w/C0)**2*er-1j*w*MU0*sig)/(1j*w*MU0)*exact(p)
    r=fem.solve(frequency_Hz,er,sig,current);ref=exact(fem.points)
    error=math.sqrt(float(np.sum(np.abs(r["E_quad"]-ref)**2*fem.V[:,None,None]/4)/np.sum(np.abs(ref)**2*fem.V[:,None,None]/4)))
    power_error=abs(r["source_power_W"]-r["loss_W"])/max(r["loss_W"],1e-30)
    T,thermal=fem.thermal(r["loss_W_m3"],1.,1000.,2.,4)
    return {"n":n,"cells":len(tets),"edges":len(fem.edges),"free_dofs":r["dofs"],"relative_field_L2_error":error,"grade":100*max(0,1-error),"linear_residual":r["residual"],"power_balance":power_error,"loss_W":r["loss_W"],"thermal":thermal,"scope":"analytic driven homogeneous lossy PEC cavity, edge FEM and one-way RF-to-heat"}
