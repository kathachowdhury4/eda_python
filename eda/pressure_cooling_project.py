"""Conforming three-dimensional solid-fluid conduction with developed duct flow.
One fluid slab and at least one solid slab; pressure-driven axial Stokes velocity
with no-slip interface/walls. Steady one-way momentum-to-energy coupling,
temperature-independent materials and low-Peclet Galerkin scope.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import math
import numpy as np
from .simulation_project import prepare_project,number
from .mesh_solver import tetra_data,assemble,constraints,scalar_fem
from .geometry import geo
from .spec import require,clean,result

@_eda_instrument("pressure_cooling_project.solve")
def solve(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    c=prepare_project(p,True);v,t,vol,mat,ls,props=(c[k] for k in ("v","t","vol","mat","ls","props"))
    require(not c["is_import"] and len(ls)>=2 and not c["conv"] and not c["flux"] and set(p["temperature_k"])=={"x_min"},"Rectangular solid/fluid stack, inlet temperature, remaining insulated")
    require(set(d)=={"fluid_material","dynamic_viscosity_pa_s","density_kg_m3","pressure_gradient_pa_m","volumetric_heat_capacity_j_m3k","analytic_momentum_reference"} and type(d["analytic_momentum_reference"]) is bool,"Pressure cooling controls")
    names=[l["name"] for l in ls];require(d["fluid_material"] in names,"Named fluid layer")
    j=names.index(d["fluid_material"]);mu=number(d["dynamic_viscosity_pa_s"]);rho=number(d["density_kg_m3"]);G=number(d["pressure_gradient_pa_m"]);cp=number(d["volumetric_heat_capacity_j_m3k"])
    require(mu>0 and rho>0 and G>=0 and cp>0,"Positive fluid properties, nonnegative pressure gradient")
    fluid=mat==j;tf_global=t[fluid];used=np.unique(tf_global);lookup=np.full(len(v),-1,dtype=int);lookup[used]=np.arange(len(used))
    vf=v[used];tf=lookup[tf_global];L,W,H=np.ptp(vf,axis=0);zmin,zmax=vf[:,2].min(),vf[:,2].max()
    walls=np.where((vf[:,1]==vf[:,1].min())|(vf[:,1]==vf[:,1].max())|(vf[:,2]==zmin)|(vf[:,2]==zmax))[0]
    require(len(walls)<len(vf),"Fluid cross-section requires interior nodes")
    _,_,fv,U,R,flow_res,gu,_=scalar_fem(vf,tf,mu,G,[[int(i),0.] for i in walls])
    require(min(U)>=-1e-10*max(1.,max(U)),"Negative axial velocity")
    Q=float(fv@U[tf].mean(axis=1))/L;A=W*H;Re=rho*Q/A*(2*W*H/(W+H))/mu
    require(Re<2000,"Outside laminar fully developed scope")
    fpower=G*Q*L;dissipation=mu*float(fv@np.sum(gu**2,axis=1))
    require(abs(dissipation-fpower)<=1e-8*max(fpower,1e-12)+1e-12,"Fluid mechanical energy balance")
    wall_balance=abs(float(R.sum()+G*fv.sum()));require(wall_balance<=1e-8*max(G*fv.sum(),1e-12)+1e-12,"Axial force balance")
    velocity=np.zeros(len(v));velocity[used]=U
    # Consistent integration of N_i * u(x) * dN_j/dx using tetrahedral mass matrix.
    _,_,_,g,_=tetra_data(v,t);k=props["k_w_mk"];q=props["heat_w_m3"];require(min(q)>=0,"Nonnegative heating")
    cp_cell=np.where(fluid,cp,0.);cell_u=velocity[t]
    pe=cp_cell*np.max(abs(cell_u),axis=1)*np.ptp(v[t,0],axis=1)/(2*k);require(max(pe)<=1.,"Cell Peclet >1; refine or reduce pressure drop")
    diffusion=np.einsum("eij,ekj,e->eik",g,g,k*vol)
    weights=vol[:,None]/20*(cell_u.sum(axis=1)[:,None]+cell_u)*cp_cell[:,None]
    adv=weights[:,:,None]*g[:,None,:,0];local=diffusion+adv
    M=assemble(t,local,len(v));f=np.zeros(len(v));np.add.at(f,t.ravel(),np.repeat(q*vol/4,4))
    fixed={int(i):float(x) for i,x in c["thermal"]};T,r,err=constraints(M,f,fixed);require(min(T)>0,"Positive Kelvin")
    grad=np.einsum("eij,ei->ej",g,T[t]);adv_power=float(weights.sum(axis=1)@grad[:,0]);source=float(vol@q);inlet=float(sum(r[i] for i in fixed));balance=abs(adv_power-inlet-source)
    require(balance<=1e-7*max(source,abs(adv_power),abs(inlet),1e-10)+1e-10,"Thermal energy balance")
    # Shared-interface weak flux residual, including spatially varying fluid convection.
    cell_r=np.einsum("eij,ej->ei",local,T[t])-(q*vol/4)[:,None]
    bymat=np.zeros((len(ls),len(v)));inc=np.zeros_like(bymat,dtype=int)
    for i in range(len(ls)):
        mask=mat==i;np.add.at(bymat[i],t[mask].ravel(),cell_r[mask].ravel());np.add.at(inc[i],t[mask].ravel(),1)
    shared=(np.sum(inc>0,axis=0)>1);shared[list(fixed)]=False
    mismatch=float(max(abs(bymat[:,shared].sum(axis=0)),default=0.));require(mismatch<=1e-7*max(source,abs(inlet),abs(adv_power),1e-10)+1e-10,"Interface weak flux balance")
    refs={}
    if d["analytic_momentum_reference"]:
        a,b=max(W,H),min(W,H);series=sum(math.tanh(n*math.pi*a/(2*b))/n**5 for n in range(1,401,2));exact=G*a*b**3/(12*mu)*(1-192*b/(math.pi**5*a)*series)
        grade=None if exact==0 else 100*max(0.,1-abs(Q/exact-1));require(abs(Q)<=1e-15 if grade is None else grade>=95,"Independent rectangular channel flow reference")
        refs.update(expected_flow_m3_s=exact,momentum_grade=grade)
    # Heat equation independent exact reference for uniform zero-flow case only.
    if G==0 and np.all(k==k[0]) and np.all(q==q[0]):
        x=v[:,0];T0=p["temperature_k"]["x_min"];ex=T0+q[0]*(2*L*x-x*x)/(2*k[0]);rise=max(abs(ex-T0));error=float(max(abs(T-ex)))
        tg=None if rise==0 else 100*max(0.,1-error/rise);require(error<=1e-9 if tg is None else tg>=95,"Uniform no-flow heat reference")
        refs.update(temperature_grade=tg,maximum_temperature_error_k=error)
    metrics=dict(volume_flow_m3_s=Q,reynolds=Re,maximum_temperature_k=float(max(T)),max_cell_peclet=float(max(pe)),heat_generation_w=source,advective_heat_removal_w=adv_power,inlet_diffusive_reaction_w=inlet,energy_balance_error_w=balance,interface_residual_w=mismatch,flow_force_balance_n=wall_balance,flow_free_residual=flow_res,viscous_dissipation_w=dissipation,pressure_power_w=fpower,free_residual_w=err)
    return clean(dict(metrics=metrics,analytic_references=refs,field=result(metrics,geometry=geo(v,t,material_ids=mat),field={"name":"Pressure-driven conjugate temperature","unit":"K","nodal_values":T,"axial_velocity_m_s":velocity,"cell_heat_flux_w_m2":-k[:,None]*grad}),qualification="not_industry_qualified"))
