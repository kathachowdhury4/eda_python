"""Fully-developed laminar rectangular duct: 3D tetrahedral axial momentum scalar solve.
No-slip lateral walls, axial pressure gradient and zero axial velocity gradient at ends.
No entrance flow, bends, turbulent closure or general pressure-velocity coupling.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from .simulation_project import prepare_project,number
from .mesh_solver import scalar_fem
from .geometry import geo
from .spec import require,clean,result
@_eda_instrument("duct_flow_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,ls=c["v"],c["t"],c["ls"];require(not c["is_import"] and len(ls)==1,"Single rectangular duct only")
    require(set(d)=={"dynamic_viscosity_pa_s","density_kg_m3","pressure_gradient_pa_m","analytic_reference"} and type(d["analytic_reference"]) is bool,"Duct flow controls")
    mu=number(d["dynamic_viscosity_pa_s"]);rho=number(d["density_kg_m3"]);G=number(d["pressure_gradient_pa_m"]);require(mu>0 and rho>0 and G>=0,"Positive fluid properties and pressure drop")
    wall=sorted({i for face in ("y_min","y_max","z_min","z_max") for f in c["face_sets"][face] for i in f})
    _,_,vol,U,r,err,grad,_=scalar_fem(v,t,mu,G,[[i,0.] for i in wall]);require(min(U)>=-1e-10*max(1.,max(U)),"Negative axial velocity")
    L,W,H=c["extent"];A=W*H;Q=float(vol@U[t].mean(axis=1))/L;mean=Q/A;Dh=2*W*H/(W+H);Re=rho*mean*Dh/mu;require(Re<2000.,"Outside laminar scope")
    flow={}
    for name in ("x_min","x_max"):
        flux=0.
        for ids in c["face_sets"][name]:
            a,b,cc=v[ids];area=np.linalg.norm(np.cross(b-a,cc-a))/2;flux+=area*float(U[ids].mean())
        flow[name]=flux
    # A geometric discretization can leave small axial edge effects; require bounded inlet/outlet mass mismatch.
    discrepancy=max(abs(flow["x_min"]-Q),abs(flow["x_max"]-Q))
    require(discrepancy<=.05*max(abs(Q),1e-20)+1e-14,"Duct flow conservation within discretization budget")
    force_balance=abs(float(r.sum()+G*vol.sum()));dissipation=mu*float(vol@np.sum(grad**2,axis=1));input_power=G*Q*L
    require(force_balance<=1e-7*max(G*vol.sum(),1e-12)+1e-10 and abs(dissipation-input_power)<=1e-7*max(input_power,1e-12)+1e-12,"Momentum/energy conservation")
    refs={}
    if d["analytic_reference"]:
        a,b=max(W,H),min(W,H);series=sum(math.tanh(n*math.pi*a/(2*b))/n**5 for n in range(1,401,2))
        exact=G*a*b**3/(12*mu)*(1-192*b/(math.pi**5*a)*series);grade=None if exact==0 else 100*max(0.,1-abs(Q/exact-1));require(abs(Q)<=1e-15 if grade is None else grade>=95,"Independent rectangular duct Fourier reference")
        refs=dict(expected_flow_m3_s=exact,grade=grade)
    metrics=dict(volume_flow_m3_s=Q,inlet_flow_m3_s=flow["x_min"],outlet_flow_m3_s=flow["x_max"],flow_discrepancy_m3_s=discrepancy,mean_speed_m_s=mean,peak_speed_m_s=float(max(U)),pressure_drop_pa=G*L,reynolds=Re,wall_force_balance_n=force_balance,viscous_dissipation_w=dissipation,pressure_power_w=input_power,free_residual_n=err)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t),field={"name":"Axial flow speed","unit":"m/s","nodal_values":U,"velocity":np.column_stack((U,np.zeros_like(U),np.zeros_like(U))),"velocity_unit":"m/s","pressure":G*(L-v[:,0]),"pressure_unit":"Pa"}),qualification="not_industry_qualified"))
