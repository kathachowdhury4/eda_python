"""Frequency-domain edge Maxwell with implicit temperature-dependent material
feedback, real full-resolution E/H and RF thermal runtime frames."""
from typing import Any as _EDAAny
import copy,math
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve
from ..spec import require
from ..upgrade081.tetra_runtime import DEFAULT as TD,build,validate as validate_mesh
from .emfem import EdgeFEM
DEFAULT={"mesh":dict(copy.deepcopy(TD),subdivisions=[5,5,5],size_m=[.1,.08,.07]),"element_order":2,"frequency_Hz":1e9,"epsilon_r":[2.,3.],"sigma_S_m":[.05,.15],"sigma_alpha_K":.002,"interface_fraction":.5,"source_A_m2":[0.,1.,0.],"boundary":"pec","thermal_conductivity_W_mK":.5,"capacity_J_m3K":1e6,"ambient_K":293.15,"duration_s":.5,"steps":5,"coupling_tolerance_K":1e-5}
def validate(p: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(p) is dict and set(p)==set(DEFAULT),"RF thermal schema");validate_mesh(p["mesh"])
    require(p["element_order"] in (1,2) and (p["element_order"]==1 or p["boundary"]=="pec"),"Edge order/boundary")
    for k,lo,hi in (("frequency_Hz",1e5,1e12),("sigma_alpha_K",-.05,.05),("interface_fraction",.01,.99),("thermal_conductivity_W_mK",.001,1000),("capacity_J_m3K",100,1e8),("ambient_K",150,1000),("duration_s",1e-5,1000),("coupling_tolerance_K",1e-8,.01)):
        require(type(p[k]) in (int,float) and math.isfinite(p[k]) and lo<=p[k]<=hi,"RF "+k)
    for k,lo,hi,n in (("epsilon_r",.01,1000,2),("sigma_S_m",1e-8,1e6,2),("source_A_m2",-1e5,1e5,3)):
        require(type(p[k]) is list and len(p[k])==n and all(type(x) in (float,int) and math.isfinite(x) and lo<=x<=hi for x in p[k]),"RF material/source")
    require(type(p["steps"]) is int and 1<=p["steps"]<=30 and p["boundary"] in ("pec","impedance"),"RF runtime control")
def run(p: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate(p);m=build(p["mesh"]);require(m.n_cells<=18000,"RF tetra budget")
    if p["element_order"]==2:
        from .higher_edge import EdgeFEM2
        require(m.n_cells<=5000,"Higher-order sparse direct budget")
        f=EdgeFEM2(m.nodes,m.tets)
    else:f=EdgeFEM(m.nodes,m.tets)
    n=len(m.nodes);t=m.tets;r=np.repeat(t,4,axis=1).ravel();c=np.tile(t,(1,4)).ravel();V=m.V
    loc=m.C[:,2];zone=(loc>=m.nodes[:,2].min()+p["interface_fraction"]*np.ptp(m.nodes[:,2])).astype(int)
    sigma=np.asarray(p["sigma_S_m"])[zone];er=np.asarray(p["epsilon_r"])[zone]
    K=sparse.coo_matrix((np.einsum("eic,ejc,e->eij",f.grad,f.grad,V*p["thermal_conductivity_W_mK"]).ravel(),(r,c)),shape=(n,n)).tocsr()
    cap=np.zeros(n);np.add.at(cap,t.ravel(),np.repeat(V*p["capacity_J_m3K"]/4,4));dt=p["duration_s"]/p["steps"];A=K+sparse.diags(cap/dt)
    bc=np.unique(f.boundary);free=np.setdiff1d(np.arange(n),bc);require(len(free)>0,"Thermal interior nodes")
    T=np.zeros(n);history=[];J=np.asarray(p["source_A_m2"])
    for i in range(p["steps"]):
        check();old=T.copy()
        for it in range(20):
            check();sig=sigma*np.exp(np.clip(p["sigma_alpha_K"]*T[t].mean(1),-4,4))
            result=f.solve(p["frequency_Hz"],er,sig,lambda x:np.broadcast_to(J,x.shape),p["boundary"])
            Q=np.zeros(n);np.add.at(Q,t.ravel(),np.repeat(V*result["loss_W_m3"]/4,4))
            nxt=np.zeros(n);nxt[free]=spsolve(A[free][:,free],(Q+cap/dt*old)[free])
            diff=float(np.max(abs(T-nxt)));T=nxt
            if diff<p["coupling_tolerance_K"]:break
        else:raise ValueError("RF thermal nonlinear coupling failed")
        residual=K@T+cap/dt*(T-old)-Q;stored=float(cap@(T-old)/dt);boundary=-float(residual[bc].sum());power=float(Q.sum())
        balance=abs(stored+boundary-power)/max(power,1e-30);require(balance<1e-7,"RF thermal balance")
        electric_balance=abs(result["source_power_W"]-result["loss_W"])/max(result["loss_W"],1e-30)
        if p["boundary"]=="pec":require(electric_balance<1e-6,"Closed PEC electric power balance")
        E=result["E_cell"];H=result["H_cell"];metrics={"step":i+1,"picard_iterations":it+1,"linear_residual":result["residual"],"thermal_balance":balance,"RF_loss_W":result["loss_W"],"source_power_W":result["source_power_W"],"closed_PEC_power_balance":electric_balance if p["boundary"]=="pec" else None,"maximum_temperature_K":float(T.max()+p["ambient_K"]),"field_dofs":result["dofs"]}
        history.append(metrics)
        emit((i+1)*dt,{"E_magnitude_V_m":np.linalg.norm(E,axis=1),"H_magnitude_A_m":np.linalg.norm(H,axis=1),"Ex_real_V_m":E[:,0].real,"Ey_real_V_m":E[:,1].real,"Ez_real_V_m":E[:,2].real,"Ex_imag_V_m":E[:,0].imag,"Ey_imag_V_m":E[:,1].imag,"Ez_imag_V_m":E[:,2].imag,"RF_loss_W_m3":result["loss_W_m3"],"temperature_K":T[t].mean(1)+p["ambient_K"]},metrics,m)
    return {"status":"completed","cells":m.n_cells,"time_s":p["duration_s"],"history":history,"scope":"Complex frequency-domain edge Maxwell, two material zones, temperature-dependent conductivity, implicit thermal feedback; PEC or first-order impedance, not antenna/radiation signoff"}
