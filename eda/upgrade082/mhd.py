"""Implicit transient quasi-static conducting-fluid electro-thermo-hydrodynamics.
Electric potential P1 FEM with motional EMF, Joule heat and Lorentz force;
conservative cell heat and SIMPLE pressure-velocity iterations, T-dependent
conductivity/viscosity and Boussinesq buoyancy. Applied B is prescribed.
"""
from typing import Any as _EDAAny
import copy,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from ..spec import require
from ..upgrade081.tetra_runtime import DEFAULT as TET,build
from ..reuse_cfd.fv3d.solver import FVCase
from ..reuse_cfd.fv3d.mesh import _FACES
from .transient import TransientSolver
DEFAULT={"mesh":dict(copy.deepcopy(TET),subdivisions=[3,3,6],size_m=[.02,.02,.04],rho_kg_m3=1000.,nu_m2_s=1e-5,inlet_velocity_m_s=.01,second_order=False),
         "steps":4,"dt_s":.02,"voltage_V":.02,"magnetic_T":[0.,.05,0.],"sigma_S_m":10.,"sigma_alpha_K":.002,"heat_capacity_J_kgK":4200.,"thermal_k_W_mK":.6,"initial_K":293.15,"inlet_K":293.15,"wall_K":293.15,"gravity_m_s2":[0.,-9.81,0.],"expansion_K":.0002,"viscosity_alpha_K":.01,"outer_iterations":100,"coupling_tol":1e-5,"inlet_direction":[0.,0.,1.]}
def validate(p: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(p) is dict and set(p)==set(DEFAULT),"MHD schema")
    from ..upgrade081.tetra_runtime import validate as mesh_validate
    mesh_validate(p["mesh"])
    require(type(p["steps"]) is int and 1<=p["steps"]<=60 and type(p["outer_iterations"]) is int and 10<=p["outer_iterations"]<=200,"MHD iteration budget")
    for k in ("magnetic_T","gravity_m_s2","inlet_direction"):
        v=np.asarray(p[k],float);require(v.shape==(3,) and np.isfinite(v).all() and np.max(abs(v))<=100,"MHD vector")
    require(abs(np.linalg.norm(p["inlet_direction"])-1)<1e-8,"Unit inlet direction")
    for k,lo,hi in (("dt_s",1e-5,10),("voltage_V",-10,10),("sigma_S_m",1e-6,1e7),("sigma_alpha_K",-.02,.02),("heat_capacity_J_kgK",10,1e5),("thermal_k_W_mK",.001,1000),("initial_K",200,600),("inlet_K",200,600),("wall_K",200,600),("expansion_K",0,.01),("viscosity_alpha_K",0,.1),("coupling_tol",1e-8,.001)):
        v=p[k];require(type(v) in (float,int) and math.isfinite(v) and lo<=v<=hi,"MHD "+k)
class Electrical:
    def __init__(self: 'Electrical',m: '_EDAAny') -> None:
        self.m=m;n=len(m.nodes);self.n=n
        verts=m.nodes[m.tets];A=np.concatenate([np.ones((len(verts),4,1)),verts-verts[:,:1]],axis=2)
        self.grad=np.linalg.inv(A)[:,1:,:].transpose(0,2,1)
        self.local=np.einsum('eik,ejk,e->eij',self.grad,self.grad,m.V)
        self.rows=np.repeat(m.tets,4,axis=1).ravel();self.cols=np.tile(m.tets,(1,4)).ravel()
        faces,c=np.unique(np.vstack([np.sort(m.tets[:,list(f)],axis=1) for f in _FACES]),axis=0,return_counts=True)
        self.inlet=np.unique(faces[(c==1)&(m.patch=="inlet")]);self.outlet=np.unique(faces[(c==1)&(m.patch=="outlet")])
        require(len(self.inlet) and len(self.outlet) and not np.intersect1d(self.inlet,self.outlet).size,"Disjoint electric terminals")
        self.fixed=np.r_[self.inlet,self.outlet];self.free=np.setdiff1d(np.arange(n),self.fixed)
    def solve(self: 'Electrical',sigma: '_EDAAny',u: '_EDAAny',B: '_EDAAny',V: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        m=self.m;mot=np.cross(u,B)
        K=sparse.coo_matrix(((self.local*sigma[:,None,None]).ravel(),(self.rows,self.cols)),shape=(self.n,self.n)).tocsr()
        rhs=np.zeros(self.n)
        np.add.at(rhs,m.tets.ravel(),(np.einsum('eik,ek->ei',self.grad,mot)*(sigma*m.V)[:,None]).ravel())
        phi=np.zeros(self.n);phi[self.inlet]=V
        if len(self.free):phi[self.free]=spsolve(K[self.free][:,self.free],(rhs-K@phi)[self.free])
        grad=np.einsum('eik,ei->ek',self.grad,phi[m.tets]);J=sigma[:,None]*(mot-grad)
        Q=np.einsum('ei,ei->e',J,J)/sigma
        residual=K@phi-rhs
        current=float(residual[self.inlet].sum());out=float(residual[self.outlet].sum());scale=max(abs(current),abs(out),np.linalg.norm(rhs,1),1e-20)
        gate=max(abs(current+out),np.linalg.norm(residual[self.free],1))/scale
        # Electrical work includes imposed mechanical motional EMF.
        power=float(np.dot(Q,m.V));work=float(np.sum(np.einsum('ei,ei->e',J,mot)*m.V))
        error=abs(power-V*current-work)/max(abs(power),abs(V*current),abs(work),1e-20)
        return phi,J,Q,{"current_A":current,"current_balance":gate,"joule_W":power,"electric_work_balance":error}
class Heat:
    def __init__(self: 'Heat',s: '_EDAAny',p: '_EDAAny') -> None:
        self.s=s;self.p=p
    def solve(self: 'Heat',old: '_EDAAny',T: '_EDAAny',Q: '_EDAAny',dt: '_EDAAny') -> 'tuple[_EDAAny, ...]':
        s=self.s;m=s.m;p=self.p;n=m.n_cells;P,N=s.P,s.N;Pb=s.Pb
        cp=p["heat_capacity_J_kgK"];k=p["thermal_k_W_mK"];mass=s.c.rho*cp*m.V/dt
        F=s.F[s.int]*cp;Fb=s.F[s.bnd]*cp;D=k*s.dcoef
        diag=mass.copy();rhs=mass*old+Q*m.V
        np.add.at(diag,P,D+np.maximum(F,0));np.add.at(diag,N,D+np.maximum(-F,0))
        db=k*s.dcoef_b;fixed=s.is_in|s.is_wall;Tb=T[Pb].copy();Tb[s.is_in]=p["inlet_K"];Tb[s.is_wall]=p["wall_K"]
        # Any outlet backflow uses inlet reservoir temperature.
        Tb[s.is_out & (Fb<0)]=p["inlet_K"]
        np.add.at(diag,Pb[fixed],db[fixed]);np.add.at(rhs,Pb[fixed],db[fixed]*Tb[fixed])
        np.add.at(diag,Pb,np.maximum(Fb,0));np.add.at(rhs,Pb,np.maximum(-Fb,0)*Tb)
        grad=s.grad(T,Tb);gf=s.w[:,None]*grad[P]+(1-s.w[:,None])*grad[N]
        corr=k*np.einsum('ij,ij->i',gf,s.Tvec);np.add.at(rhs,P,corr);np.add.at(rhs,N,-corr)
        A=sparse.csr_matrix((np.r_[diag,-D-np.maximum(-F,0),-D-np.maximum(F,0)],(np.r_[np.arange(n),P,N],np.r_[np.arange(n),N,P])),shape=(n,n))
        # Solve deviations from a fixed absolute reference to avoid cancellation of large terms.
        ref=p["initial_K"];new=spsolve(A,rhs-A@np.full(n,ref))+ref
        accumulation=float(np.dot(mass,new-old));boundary=float(np.sum(db[fixed]*(new[Pb[fixed]]-Tb[fixed])))
        adv=float(np.sum(np.maximum(Fb,0)*(new[Pb]-ref)-np.maximum(-Fb,0)*(Tb-ref)))
        source=float(np.dot(Q,m.V));balance=abs(accumulation+boundary+adv-source)/max(abs(accumulation)+abs(boundary)+abs(adv)+abs(source),1e-10)
        return new,{"thermal_balance":balance,"heat_source_W":source,"thermal_accumulation_W":accumulation,"conductive_boundary_W":boundary,"advective_boundary_W":adv}
def run(p: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate(p);m=build(p["mesh"]);c=p["mesh"];require(m.n_cells<=18000,"Coupled tetra mesh budget")
    case=FVCase(nu=c["nu_m2_s"],rho=c["rho_kg_m3"],u_inlet=tuple(c["inlet_velocity_m_s"]*np.asarray(p["inlet_direction"])),second_order=c["second_order"],turbulent=c["turbulent"])
    s=TransientSolver(m,case);s.u[:]=0;s.temperature[:]=p["initial_K"];s.reference_temperature=p["initial_K"];s.viscosity_coefficient=p["viscosity_alpha_K"]
    e=Electrical(m);h=Heat(s,p);B=np.asarray(p["magnetic_T"]);g=np.asarray(p["gravity_m_s2"]);history=[]
    for step in range(1,p["steps"]+1):
        check();old=s.temperature.copy();s.begin(p["dt_s"])
        for it in range(1,p["outer_iterations"]+1):
            check();T=s.temperature.copy();sigma=p["sigma_S_m"]*np.exp(np.clip(-p["sigma_alpha_K"]*(T-p["initial_K"]),-4,4))
            phi,J,Q,em=e.solve(sigma,s.u,B,p["voltage_V"])
            s.body_force=np.cross(J,B)-case.rho*p["expansion_K"]*(T-p["initial_K"])[:,None]*g
            r,du=s.correct()
            new,heat=h.solve(old,T,Q,p["dt_s"])
            dt=float(np.max(abs(new-T)));s.temperature=new
            require(np.isfinite(s.u).all() and np.isfinite(new).all() and np.max(abs(new))<1000,"Coupled transient divergence")
            if r<p["coupling_tol"] and du<p["coupling_tol"]*10 and dt<p["coupling_tol"]:break
        else:raise ValueError("Coupled transient failed nonlinear iteration gate")
        # Re-evaluate conservation at converged coupled state.
        sigma=p["sigma_S_m"]*np.exp(np.clip(-p["sigma_alpha_K"]*(s.temperature-p["initial_K"]),-4,4))
        phi,J,Q,em=e.solve(sigma,s.u,B,p["voltage_V"]);new,heat=h.solve(old,s.temperature,Q,p["dt_s"])
        require(em["current_balance"]<1e-6 and em["electric_work_balance"]<1e-6 and heat["thermal_balance"]<.01,"Coupled conservation gate")
        s.temperature=new
        met={"step":step,"physical_time_s":step*p["dt_s"],"iterations":it,"continuity":r,"velocity_change":du,**em,**heat};history.append(met)
        emit(step*p["dt_s"],{"temperature_K":new,"potential_V":phi[m.tets].mean(1),"current_density_A_m2":np.linalg.norm(J,axis=1),"joule_W_m3":Q,"velocity_m_s":np.linalg.norm(s.u,axis=1),"velocity_x_m_s":s.u[:,0],"velocity_y_m_s":s.u[:,1],"velocity_z_m_s":s.u[:,2],"pressure_Pa":s.p,"eddy_viscosity_m2_s":s.nu_eff()-case.nu*np.exp(np.clip(-s.viscosity_coefficient*(new-s.reference_temperature),-4,4))},met,m)
    return {"status":"completed","cells":m.n_cells,"time_s":p["steps"]*p["dt_s"],"history":history,"scope":"Transient quasi-static conducting-fluid MHD: applied B, not fully coupled wave Maxwell or solid/fluid conjugate geometry."}
