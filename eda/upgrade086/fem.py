"""P1 tetrahedral electro-thermo-elastic FEM. SI units, explicit Dirichlet BCs.

Piecewise constant material, consistent mass, nodal temperatures and displacements.
No plasticity, contact, edge Maxwell, or arbitrary CAD claims.
"""
from typing import Any as _EDAAny
import math
import numpy as np
from scipy.sparse import coo_matrix,diags
from scipy.sparse.linalg import spsolve,cg
from ..spec import require
from ..reuse_cfd.fv3d.mesh import box_tets
from ..upgrade082.geometry import refine

class Tetra:
    def __init__(self: 'Tetra',nodes: '_EDAAny',tets: '_EDAAny') -> None:
        self.x=np.asarray(nodes,float);t=np.asarray(tets)
        require(self.x.ndim==2 and self.x.shape[1]==3 and 4<=len(self.x)<=200000 and np.isfinite(self.x).all(),"3D node budget")
        require(t.dtype.kind in 'iu' and t.ndim==2 and t.shape[1]==4 and 1<=len(t)<=300000 and t.min()>=0 and t.max()<len(self.x),"Tetra topology")
        require(len(np.unique(np.sort(t,axis=1),axis=0))==len(t) and len(np.unique(t))==len(self.x),"Duplicate elements or unused nodes")
        self.t=t.astype(np.int64);v=self.x[self.t];D=v[:,1:]-v[:,:1];det=np.linalg.det(D)
        scale=np.max(np.linalg.norm(D,axis=2),axis=1)
        require(np.all(abs(det)>1e-12*scale**3),"Degenerate or sliver tetra")
        self.vol=abs(det)/6
        inv=np.linalg.inv(D);g=inv.transpose(0,2,1);self.grad=np.concatenate([-g.sum(axis=1,keepdims=True),g],axis=1)
        self.n=len(self.x);self.r=np.repeat(self.t,4,axis=1).ravel();self.c=np.tile(self.t,(1,4)).ravel()
        faces,cnt=np.unique(np.sort(np.vstack([self.t[:,[j for j in range(4) if j!=i]] for i in range(4)]),axis=1),axis=0,return_counts=True)
        require(cnt.max()<=2,"Nonmanifold faces");self.boundary=faces[cnt==1];self.bn=np.unique(self.boundary)
    def coefficient(self: 'Tetra',value: '_EDAAny',positive: 'bool'=True) -> '_EDAAny':
        x=np.broadcast_to(np.asarray(value,float),self.vol.shape)
        require(np.isfinite(x).all() and (not positive or np.all(x>0)),"Invalid cell coefficient");return x
    def assembly(self: 'Tetra',v: '_EDAAny') -> '_EDAAny':
        return coo_matrix((v.ravel(),(self.r,self.c)),shape=(self.n,self.n)).tocsr()
    def stiffness(self: 'Tetra',k: '_EDAAny') -> '_EDAAny':
        a=np.asarray(k,float)
        if a.ndim>=2:
            a=np.broadcast_to(a,(len(self.t),3,3))
            require(np.isfinite(a).all() and np.max(abs(a-a.transpose(0,2,1)))<=1e-10*max(1,np.max(abs(a))) and np.all(np.linalg.eigvalsh(a)>0),"SPD conductivity")
            local=np.einsum('eic,ecd,ejd,e->eij',self.grad,a,self.grad,self.vol)
        else:local=np.einsum('eic,ejc,e->eij',self.grad,self.grad,self.vol*self.coefficient(k))
        return self.assembly(local)
    def mass(self: 'Tetra',c: '_EDAAny') -> '_EDAAny':
        return self.assembly((self.vol*self.coefficient(c))[:,None,None]*(np.ones((4,4))+np.eye(4))/20)
    def load(self: 'Tetra',q: '_EDAAny') -> '_EDAAny':
        out=np.zeros(self.n);np.add.at(out,self.t.ravel(),np.repeat(self.vol*self.coefficient(q,False)/4,4));return out
    def field(self: 'Tetra',u: '_EDAAny') -> '_EDAAny':return np.einsum('eic,ei->ec',self.grad,np.asarray(u)[self.t])
    def solve(self: 'Tetra',A: '_EDAAny',b: '_EDAAny',indices: '_EDAAny',values: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        i=np.asarray(indices);v=np.asarray(values,float);b=np.asarray(b,float)
        require(i.dtype.kind in 'iu' and i.ndim==1 and len(i)>0 and len(i)==len(np.unique(i)) and i.min()>=0 and i.max()<A.shape[0],"Dirichlet node indices")
        require(v.shape==i.shape and b.shape==(A.shape[0],) and np.isfinite(v).all() and np.isfinite(b).all(),"Boundary values")
        f=np.setdiff1d(np.arange(A.shape[0]),i);u=np.zeros(A.shape[0]);u[i]=v
        if len(f):
            G=A[f][:,f];rhs=b[f]-A[f][:,i]@v
            require(np.all(G.diagonal()>0),"Nonpositive stiffness diagonal")
            if len(f)>3000:
                u[f],info=cg(G,rhs,rtol=1e-10,atol=0,M=diags(1/G.diagonal()),maxiter=5000);require(info==0,"CG convergence")
            else:u[f]=spsolve(G,rhs)
            residual=np.linalg.norm(G@u[f]-rhs)/max(np.linalg.norm(rhs),np.linalg.norm(b[f]),1e-30)
        else:residual=0.
        require(np.isfinite(u).all() and residual<1e-7,"Finite solution and residual")
        return u,float(residual)
    def elastic(self: 'Tetra',T: '_EDAAny',young: '_EDAAny',poisson: '_EDAAny',alpha: '_EDAAny',reference: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        E=float(young);nu=float(poisson);require(E>0 and -1<nu<.499 and math.isfinite(alpha),"Elastic material")
        mu=E/(2*(1+nu));lam=E*nu/((1+nu)*(1-2*nu));D=np.zeros((6,6));D[:3,:3]=lam;D[:3,:3]+=2*mu*np.eye(3);D[3:,3:]=mu*np.eye(3)
        B=np.zeros((len(self.t),6,12))
        for a in range(4):
            gx,gy,gz=self.grad[:,a].T;j=3*a
            B[:,0,j]=gx;B[:,1,j+1]=gy;B[:,2,j+2]=gz
            B[:,3,j]=gy;B[:,3,j+1]=gx;B[:,4,j+1]=gz;B[:,4,j+2]=gy;B[:,5,j]=gz;B[:,5,j+2]=gx
        thermal=np.zeros((len(self.t),6));thermal[:,:3]=(alpha*(np.asarray(T)[self.t].mean(1)-reference))[:,None]
        ke=np.einsum('eki,kl,elj,e->eij',B,D,B,self.vol);dof=(3*self.t[:,:,None]+np.arange(3)).reshape(-1,12)
        K=coo_matrix((ke.ravel(),(np.repeat(dof,12,axis=1).ravel(),np.tile(dof,(1,12)).ravel())),shape=(3*self.n,3*self.n)).tocsr()
        fe=np.einsum('eki,kl,el,e->ei',B,D,thermal,self.vol);b=np.zeros(3*self.n);np.add.at(b,dof.ravel(),fe.ravel())
        u,res=self.solve(K,b,fixed,values);strain=np.einsum('eki,ei->ek',B,u[dof]);stress=(strain-thermal)@D.T
        return u.reshape(-1,3),stress,res

def box(counts: '_EDAAny',size: '_EDAAny') -> '_EDAAny':
    require(isinstance(counts,list) and len(counts)==3 and all(type(i) is int and 1<=i<=50 for i in counts) and math.prod(counts)<=40000,"Box mesh budget")
    L=np.asarray(size,float);require(L.shape==(3,) and np.all(L>0) and np.isfinite(L).all(),"Box size")
    return box_tets(tuple(counts),tuple(L))
def scalar(nodes: '_EDAAny',tets: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    m=Tetra(nodes,tets);K=m.stiffness(conductivity);b=m.load(source);u,r=m.solve(K,b,fixed,values)
    return dict(values=u.tolist(),gradient=m.field(u).tolist(),residual=r,reaction=(K@u-b).tolist(),volume=float(m.vol.sum()))
def electrothermal(counts: '_EDAAny',size: '_EDAAny',voltage: '_EDAAny',sigma: '_EDAAny',alpha_sigma: '_EDAAny',thermal_k: '_EDAAny',ambient: '_EDAAny',young: '_EDAAny',poisson: '_EDAAny',expansion: '_EDAAny',tolerance: 'float'=1e-8,max_iter: 'int'=100) -> 'dict[_EDAAny, _EDAAny]':
    """Nonlinear DC Joule feedback, thermal conduction and one-way linear stress.
    Electric opposite x faces; all exterior surfaces isothermal; x=0 clamped.
    """
    x,t=box(counts,size);m=Tetra(x,t)
    require(sigma>0 and thermal_k>0 and ambient>0 and 0<tolerance<=1e-3 and 1<=max_iter<=300,"Material/control domain")
    low=np.flatnonzero(np.isclose(x[:,0],0,atol=1e-12*size[0]));high=np.flatnonzero(np.isclose(x[:,0],size[0],atol=1e-12*size[0]))
    fixed=np.r_[low,high];bc=np.r_[np.zeros(len(low)),np.full(len(high),voltage)]
    T=np.full(m.n,ambient);K=m.stiffness(thermal_k);hist=[]
    for it in range(max_iter):
        sig=sigma*(1+alpha_sigma*(T[t].mean(1)-ambient));require(np.all(sig>0),"Negative conductivity in thermal feedback")
        G=m.stiffness(sig);phi,r=m.solve(G,np.zeros(m.n),fixed,bc);j=sig*np.sum(m.field(phi)**2,axis=1);b=m.load(j)
        nextT,rt=m.solve(K,b,m.bn,np.full(len(m.bn),ambient));err=float(np.max(abs(nextT-T))/max(1.,np.max(abs(nextT-ambient))))
        hist.append(err)
        if err<=tolerance:T=nextT;break
        T=.5*T+.5*nextT
    else:raise ValueError("Electrothermal fixed point did not converge")
    u,stress,rs=m.elastic(T,young,poisson,expansion,ambient,(3*low[:,None]+np.arange(3)).ravel(),np.zeros(3*len(low)))
    heat=float(j@m.vol);electrical=float(phi@(G@phi));outflow=float(-(K@T-b)[m.bn].sum())
    newx=x+u;newvol=np.linalg.det(newx[t[:,1:]]-newx[t[:,:1]])
    oldvol=np.linalg.det(x[t[:,1:]]-x[t[:,:1]])
    require(np.all(newvol*oldvol>0),"Thermoelastic displacement inverted mesh")
    return dict(nodes=x.tolist(),tets=t.tolist(),voltage=phi.tolist(),temperature=T.tolist(),displacement=u.tolist(),stress=stress.tolist(),deformed_nodes=newx.tolist(),joule_W=heat,electric_W=electrical,thermal_out_W=outflow,history=hist,residuals=[r,rt,rs],mesh_volume=float(m.vol.sum()))
def transient(nodes: '_EDAAny',tets: '_EDAAny',conductivity: '_EDAAny',capacity: '_EDAAny',source: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny',initial: '_EDAAny',duration: '_EDAAny',dt: '_EDAAny',tolerance: 'float'=1e-4,resume: '_EDAAny'=None) -> 'dict[_EDAAny, _EDAAny]':
    """Adaptive backward Euler with step-doubling local estimator and restart state."""
    m=Tetra(nodes,tets);K=m.stiffness(conductivity);M=m.mass(capacity);b=m.load(source)
    require(duration>0 and dt>0 and 0<tolerance<.1,"Transient controls")
    import hashlib,json
    key=hashlib.sha256(json.dumps([nodes,tets,conductivity,capacity,source,fixed,values],sort_keys=True,allow_nan=False).encode()).hexdigest()
    if resume is not None:require(resume['configuration_sha256']==key,"Restart configuration mismatch")
    u=np.asarray(initial if resume is None else resume['values'],float);time=0. if resume is None else float(resume['time'])
    require(u.shape==(m.n,) and np.isfinite(u).all() and 0<=time<duration,"Transient initial state")
    h=min(dt,duration-time) if resume is None else float(resume['next_dt']);accepted=[];rejected=0
    def step(u: '_EDAAny',h: '_EDAAny') -> '_EDAAny':return m.solve(K+M/h,b+M@u/h,fixed,values)[0]
    for it in range(10000):
        if time>=duration-1e-13*duration:break
        h=min(h,duration-time);require(h>duration*1e-12,"Transient step underflow")
        big=step(u,h);small=step(step(u,h/2),h/2);err=float(np.linalg.norm(small-big)/max(np.linalg.norm(small),1e-12))
        if err>tolerance:rejected+=1;h*=max(.2,.8*math.sqrt(tolerance/err));continue
        u=small;time+=h;accepted.append([time,h,err]);h*=min(2.,max(.5,.9*math.sqrt(tolerance/max(err,1e-30))))
    else:raise ValueError("Transient step budget")
    return dict(values=u.tolist(),time=time,next_dt=h,configuration_sha256=key,accepted=accepted,rejected=rejected)
def adaptive_scalar(nodes: '_EDAAny',tets: '_EDAAny',conductivity: '_EDAAny',source: '_EDAAny',fixed: '_EDAAny',values: '_EDAAny',fraction: 'float'=.25) -> 'dict[_EDAAny, _EDAAny]':
    m=Tetra(nodes,tets);K=m.stiffness(conductivity);u,_=m.solve(K,m.load(source),fixed,values)
    # Flux-gradient indicator, longest-edge conforming bisection with parent map.
    eta=np.linalg.norm(m.field(u),axis=1)*np.cbrt(m.vol)
    v,t,parent=refine(m.x,m.t,eta,fraction)
    from scipy.spatial import cKDTree
    # Preserve exact original solution on old nodes; midpoint interpolation uses nearest enclosing old tet.
    transferred=np.empty(len(v));transferred[:m.n]=u
    centers=m.x[m.t].mean(1);tree=cKDTree(centers)
    for i in range(m.n,len(v)):
        candidates=np.atleast_1d(tree.query(v[i],k=min(32,len(m.t)))[1]);found=False
        for c in candidates:
            p=m.x[m.t[c]];w=np.linalg.solve((p[1:]-p[0]).T,v[i]-p[0]);w=np.r_[1-w.sum(),w]
            if w.min()>=-1e-9:transferred[i]=w@u[m.t[c]];found=True;break
        require(found,"Refinement field interpolation failed")
    return dict(nodes=v.tolist(),tets=t.tolist(),parents=parent.tolist(),transferred=transferred.tolist(),old_volume=float(m.vol.sum()),new_volume=float(Tetra(v,t).vol.sum()))
