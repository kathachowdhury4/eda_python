"""Transient, two-way DC electrothermal project with final linear thermoelasticity.
Implicit lumped-mass P1 FEM; temperature-dependent electrical conductivity,
time-varying voltage scale; no electromagnetic waves or nonlinear mechanics.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np
from scipy.sparse import diags
from scipy.sparse.linalg import factorized
from .simulation_project import prepare_project,number,write_vtu
from .mesh_solver import tetra_data,assemble,constraints,elasticity
from .geometry import geo
from .spec import require,result,clean,ValidationError
from .viewer import scene,html_viewer

@_eda_instrument("transient_project.solve_transient")
def solve_transient(p: '_EDAAny',d: '_EDAAny') -> '_EDAAny':
    keys={"duration_step_s","voltage_scale","initial_temperature_k","materials","coupling_tolerance_k","max_iterations","relaxation","analytic_adiabatic_reference"}
    require(isinstance(d,dict) and set(d)==keys,"Transient schema")
    require(p.get("analytic_reference") is False,"Set steady analytic_reference false for transient projects")
    C=prepare_project(p,True);v,t,mat,vol,props,ls=(C[k] for k in ("v","t","mat","vol","props","ls"))
    dt=number(d["duration_step_s"]);scale=d["voltage_scale"];tol=number(d["coupling_tolerance_k"]);relax=number(d["relaxation"]);limit=d["max_iterations"]
    require(dt>0 and isinstance(scale,list) and 1<=len(scale)<=400 and 1e-10<=tol<=1e-3 and 0<relax<=1 and type(limit)is int and 1<=limit<=100,"Time/coupling controls")
    scale=[number(x) for x in scale];require(len(t)*len(scale)*limit<=20_000_000,"Transient work budget")
    law=d["materials"];require(isinstance(law,dict) and set(law)=={l["name"] for l in ls},"Transient material coefficients by name")
    for entry in law.values():
        require(isinstance(entry,dict) and set(entry)=={"volumetric_heat_capacity_j_m3k","resistivity_temp_coeff_per_k"},"Transient material schema")
        require(number(entry["volumetric_heat_capacity_j_m3k"])>0 and number(entry["resistivity_temp_coeff_per_k"])>=0,"Positive heat capacity and nonnegative TCR")
    capacity=np.array([law[l["name"]]["volumetric_heat_capacity_j_m3k"] for l in ls])[mat]
    beta=np.array([law[l["name"]]["resistivity_temp_coeff_per_k"] for l in ls])[mat]
    n=len(v);_,_,_,g,_=tetra_data(v,t);K0=np.einsum("tij,tkj->tik",g,g)*vol[:,None,None]
    K=assemble(t,K0*props["k_w_mk"][:,None,None],n)
    M=np.zeros(n);np.add.at(M,t.ravel(),np.repeat(capacity*vol/4,4))
    f0=np.zeros(n)
    def area(f: '_EDAAny') -> 'float':
        a,b,c=v[f];return float(np.linalg.norm(np.cross(b-a,c-a))/2)
    for r in C["robin"]:
        ids=np.array(r["face"]);a=area(ids);h=r["h"]
        K+=assemble(ids[None,:],(h*a/12*(np.ones((3,3))+np.eye(3)))[None,:,:],n)
        f0[ids]+=h*a*r["ambient"]/3
    inward=0.
    for r in C["neumann"]:
        ids=np.array(r["face"]);power=area(ids)*r["inward_flux"];f0[ids]+=power/3;inward+=power
    fixed={i:x for i,x in C["thermal"]};ix=np.array(sorted(fixed),int);free=np.setdiff1d(np.arange(n),ix);fixedvals=np.array([fixed[i] for i in ix])
    y=np.full(n,number(d["initial_temperature_k"]));require(np.min(y)>0 and np.allclose(y[ix],fixedvals,rtol=0,atol=1e-10),"Initial temperature must match all initial temperature constraints")
    A=(K+diags(M/dt)).tocsr();thermal_solve=factorized(A[free][:,free].tocsc()) if len(free) else None
    known=A[free][:,ix]@fixedvals
    frames=[dict(time_s=0.,values=y.copy())];stride=max(1,math.ceil(len(scale)/49));history=[];energy_change=0.;integrated=0.
    for step,gain in enumerate(scale,1):
        old=y.copy();trial=old.copy();electric={i:gain*x for i,x in C["electric"]}
        for it in range(1,limit+1):
            den=1+beta*(trial[t].mean(axis=1)-C["tref"])
            require(np.all(np.isfinite(den)) and np.min(den)>0,"Nonphysical conductivity law")
            sigma=props["sigma_s_m"]/den
            KE=assemble(t,K0*sigma[:,None,None],n);potential,er,eerr=constraints(KE,np.zeros(n),electric)
            grad=np.einsum("tij,ti->tj",g,potential[t]);joule=sigma*np.sum(grad**2,axis=1)
            power=float(vol@joule);external=sum(x*er[i] for i,x in electric.items())
            noise=128*np.finfo(float).eps*float(sigma.max())*float(np.ptp(v,axis=0).max())*max(abs(x) for x in electric.values())**2
            require(abs(power-external)<=1e-6*max(abs(power),abs(external))+noise+1e-15,"Electrical power conservation failure")
            heat=joule+props["heat_w_m3"];f=f0.copy();np.add.at(f,t.ravel(),np.repeat(heat*vol/4,4))
            rhs=f+M*old/dt;candidate=np.empty(n);candidate[ix]=fixedvals
            if len(free):candidate[free]=thermal_solve(rhs[free]-known)
            require(np.isfinite(candidate).all() and np.min(candidate)>0,"Nonphysical thermal result")
            closure=float(np.max(np.abs(candidate-trial)))
            if closure<=tol:
                den_new=1+beta*(candidate[t].mean(axis=1)-C["tref"])
                require(np.min(den_new)>0,"Nonphysical conductivity at accepted state")
                material_closure=float(np.max(np.abs(den_new-den)/den))
                require(material_closure<=1e-6,"Material fixed point not converged")
                y=candidate;break
            trial+=relax*(candidate-trial)
        else:raise ValidationError(f"Coupling did not converge at step {step}")
        residual=A@y-rhs;free_res=float(np.max(np.abs(residual[free]))) if len(free) else 0.
        transfer=sum(r["h"]*area(r["face"])*(np.mean(y[r["face"]])-r["ambient"]) for r in C["robin"])
        source=float(heat@vol);stored=float(M@(y-old));dir_power=float(residual[ix].sum())
        balance=abs(stored/dt+transfer-source-inward-dir_power)
        roundoff=128*np.finfo(float).eps*(float(np.sum(M)*max(abs(y))/dt)+float(np.max(props["k_w_mk"]))*float(np.ptp(v,axis=0).max())*float(np.max(np.abs(y))))
        scale_w=max(abs(stored/dt),abs(transfer),abs(source),abs(inward),abs(dir_power),1e-15)
        require(balance<=1e-6*scale_w+roundoff and free_res<=1e-7*scale_w+roundoff,"Thermal step conservation/residual failure")
        energy_change+=stored;integrated+=dt*(source+inward+dir_power-transfer)
        history.append(dict(time_s=step*dt,joule_power_w=power,electrical_power_error_w=abs(power-external),electrical_residual_a=eerr,thermal_balance_error_w=balance,thermal_free_residual_w=free_res,coupling_residual_k=closure,material_relative_closure=material_closure,iterations=it,stored_energy_change_j=energy_change,integrated_net_energy_j=integrated,max_temperature_k=float(y.max()),min_temperature_k=float(y.min())))
        if step%stride==0 or step==len(scale):frames.append(dict(time_s=step*dt,values=y.copy()))
    final_grad=np.einsum("tij,ti->tj",g,y[t])
    elastic=elasticity(v,t,props["young_pa"],props["poisson"],y[t].mean(axis=1)-C["tref"],props["alpha_per_k"],[[i,j,0.] for i in C["fixed_nodes"] for j in range(3)],C["traction"])
    expected_force=sum((np.array(r["traction"])*area(r["face"]) for r in C["traction"]),np.zeros(3))
    force_error=float(np.linalg.norm(np.array(elastic["metrics"]["reaction_n"])+expected_force))
    force_scale=max(float(np.linalg.norm(expected_force)),float(np.max(np.abs(props["young_pa"]*props["alpha_per_k"]*(y[t].mean(axis=1)-C["tref"]))))*float(np.ptp(v,axis=0).max())**2,1e-12)
    require(force_error<=1e-6*force_scale+1e-10,"Final mechanical equilibrium failure")
    ref={}
    require(type(d["analytic_adiabatic_reference"]) is bool,"Boolean analytic reference request")
    if d["analytic_adiabatic_reference"]:
        # Adiabatic homogeneous block with uniform field and initial reference
        # temperature: C dθ/dt=σ0 E(t)^2/(1+βθ).
        require(not C["is_import"] and len(ls)==1 and not C["thermal"] and not C["robin"] and not C["neumann"] and ls[0]["heat_w_m3"]==0 and set(p["voltage_v"])=={"x_min","x_max"} and d["initial_temperature_k"]==C["tref"],"Adiabatic analytic reference outside domain")
        volt=p["voltage_v"]["x_max"]-p["voltage_v"]["x_min"];B=props["sigma_s_m"][0]*(volt/C["w"])**2*dt/float(capacity[0])*sum(x*x for x in scale);b=float(beta[0])
        theta=2*B/(1+math.sqrt(1+2*b*B))
        error=float(np.max(np.abs(y-C["tref"]-theta)))
        if theta==0:require(error<=1e-9,"Zero rise reference failed");ref["temperature_rise"]={"zero_gate_pass":True,"max_abs_error_k":error}
        else:
            grade=max(0.,100*(1-error/theta));require(grade>=95,"Adiabatic thermal reference below 95")
            ref["temperature_rise"]={"grade":grade,"expected_rise_k":theta,"max_abs_error_k":error}
        reference_volume=p["width_m"]*p["depth_m"]*ls[0]["thickness_m"]
        exact_power=props["sigma_s_m"][0]*(volt*scale[-1]/C["w"])**2*reference_volume/(1+b*theta)
        exact_energy=capacity[0]*reference_volume*theta
        if exact_energy==0:require(abs(energy_change)<=1e-10,"Zero energy reference failed");ref["stored_energy"]={"zero_gate_pass":True}
        else:
            grade=max(0.,100*(1-abs(energy_change-exact_energy)/exact_energy));require(grade>=95,"Stored-energy reference below 95");ref["stored_energy"]={"grade":grade,"expected_j":exact_energy}
        if exact_power==0:require(abs(power)<=1e-12,"Zero power reference failed");ref["final_joule_power"]={"zero_gate_pass":True}
        else:
            grade=max(0.,100*(1-abs(power-exact_power)/exact_power));require(grade>=95,"Adiabatic electrical reference below 95");ref["final_joule_power"]={"grade":grade,"expected_w":exact_power}
    metrics=dict(nodes=n,tetrahedra=len(t),steps=len(scale),duration_s=len(scale)*dt,volume_m3=float(vol.sum()),joule_power_w=power,max_temperature_k=float(y.max()),min_temperature_k=float(y.min()),thermal_energy_change_j=energy_change,integrated_net_energy_j=integrated,max_mechanical_force_imbalance_n=force_error,**elastic["metrics"])
    geometry=geo(v,t,material_ids=mat)
    fields=[result(metrics,geometry=geometry,field={"name":"Electric potential","unit":"V","nodal_values":potential,"cell_current_density_a_m2":-sigma[:,None]*grad}),result(metrics,geometry=geometry,field={"name":"Transient temperature","unit":"K","nodal_values":y,"cell_heat_flux_w_m2":-props["k_w_mk"][:,None]*final_grad},frames=frames),result(metrics,geometry=geometry,field=elastic["field"])]
    return clean(dict(metrics=metrics,history=history,analytic_references=ref,fields=fields,material_ids=mat,joule_w_m3=joule,qualification="not_industry_qualified",mesh_quality=C["mesh_quality"]))

def write_transient(p: '_EDAAny',d: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    s=solve_transient(p,d);dest=Path(dest);dest.mkdir(parents=True,exist_ok=False)
    def dump(name: '_EDAAny',obj: '_EDAAny') -> None:(dest/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    dump("project.json",p);dump("transient.json",d);dump("results.json",s);dump("history.json",s["history"]);write_vtu(dest/"final_fields.vtu",s)
    scenes=[]
    for f in s["fields"]:
        sc=scene(f["field"]["name"],"TRANSIENT-3D",f,"Transient electrothermal, final linear elastic state; not industry qualified");sc["status"]="computed_project_result";scenes.append(sc)
    (dest/"viewer.html").write_text(html_viewer(scenes));dump("manifest.json",{q.name:hashlib.sha256(q.read_bytes()).hexdigest() for q in sorted(dest.iterdir())})
    return s

if __name__=="__main__":
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("project",type=Path);ap.add_argument("transient",type=Path);ap.add_argument("destination",type=Path);a=ap.parse_args()
    s=write_transient(json.loads(a.project.read_text()),json.loads(a.transient.read_text()),a.destination);print(json.dumps({"metrics":s["metrics"],"analytic_references":s["analytic_references"]},indent=2))
