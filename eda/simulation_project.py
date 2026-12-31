"""SI-unit layered package CAD-to-multiphysics workflow, with fail-closed checks.
Scope: linear DC conduction, steady heat, one-way small-strain thermoelasticity.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from .geometry import mesh, geo, cad_solid, boundaries
from .mesh_solver import scalar_fem, elasticity
from .mesh_import import validate_import,read_gmsh22
from .spec import require, result
from .viewer import scene, html_viewer
from xml.etree.ElementTree import Element, SubElement, ElementTree

FACES = {f"{a}_{b}": (i, j) for i,a in enumerate("xyz") for j,b in enumerate(("min","max"))}
PROPS = ("sigma_s_m","k_w_mk","young_pa","poisson","alpha_per_k","heat_w_m3")
DEFAULT = {
    "name":"Homogeneous package verification",
    "width_m":.004,"depth_m":.004,"mesh":[4,4,8],
    "layers":[{"name":"Conductive solid","thickness_m":.002,
        "sigma_s_m":20000.,"k_w_mk":20.,"young_pa":1e11,
        "poisson":.25,"alpha_per_k":2e-6,"heat_w_m3":0.}],
    "voltage_v":{"x_min":0.,"x_max":.1},
    "temperature_k":{"z_min":300.,"z_max":300.},
    "convection":{},"heat_flux_w_m2":{},"clamp_faces":["z_min"],
    "traction_pa":{},"reference_temperature_k":300.,
    "analytic_reference":True
}
def number(x: 'float | int') -> 'float':
    require(type(x) in (float,int) and math.isfinite(x),"Expected finite number")
    return float(x)

def prepare_project(p: '_EDAAny',allow_unanchored_thermal: 'bool'=False,*,max_nx: 'int'=20) -> 'dict[_EDAAny, _EDAAny]':
    imported_keys=(set(DEFAULT)-{"width_m","depth_m","mesh","layers"})|{"imported_mesh","materials"}
    require(isinstance(p,dict) and set(p) in (set(DEFAULT),imported_keys),"Project schema mismatch")
    is_import="imported_mesh" in p
    require(isinstance(p["name"],str) and 1<=len(p["name"])<=100,"Project name")
    ls=p["materials" if is_import else "layers"];require(isinstance(ls,list) and 1<=len(ls)<=(32 if is_import else 8),"Material count")
    layers=[]
    for l in ls:
        keys={"name",*PROPS} if is_import else {"name","thickness_m",*PROPS}
        require(isinstance(l,dict) and set(l)==keys,"Material schema")
        require(isinstance(l["name"],str) and bool(l["name"].strip()),"Material name")
        for k in keys-{"name"}:number(l[k])
        require(all(l[k]>0 for k in ("sigma_s_m","k_w_mk","young_pa")) and -1<l["poisson"]<.5,"Invalid material")
        if not is_import:
            require(l["thickness_m"]>0,"Positive thickness")
            layers.append(dict(name=l["name"],thickness=l["thickness_m"],conductivity=l["k_w_mk"]))
    require(len({l["name"] for l in ls})==len(ls),"Unique material names")
    if is_import:
        v,t,mat,vol,nodes,face_sets,mesh_quality=validate_import(p["imported_mesh"],[l["name"] for l in ls])
        extent=np.ptp(v,axis=0);w,d=extent[:2]
    else:
        w,d=map(number,(p["width_m"],p["depth_m"]));require(w>0 and d>0,"Positive dimensions")
        res=p["mesh"];require(isinstance(res,list) and len(res)==3 and all(type(x)is int and x>0 for x in res),"Three positive integer subdivisions")
        require(math.prod(res)*len(ls)<=2400,"Project mesh budget (14400 tetrahedra)")
        v,t,mat,vol,_,_=mesh(w,d,layers,*res,max_nx=max_nx)
        surface=boundaries(t);extent=v.max(axis=0)
        nodes={name:np.where(v[:,axis]==(extent[axis] if hi else 0.))[0] for name,(axis,hi) in FACES.items()}
        face_sets={name:[list(f) for f in surface if all(v[i,axis]==(extent[axis] if hi else 0.) for i in f)] for name,(axis,hi) in FACES.items()}
        mesh_quality={"boundary_groups":{k:len(fs) for k,fs in face_sets.items()}}
    props={k:np.array([l[k] for l in ls])[mat] for k in PROPS}
    def face_map(key: '_EDAAny') -> '_EDAAny':
        m=p[key];require(isinstance(m,dict) and set(m)<=set(face_sets),f"Unknown face: {key}");return m
    def fixed(key: '_EDAAny',positive: 'bool'=False) -> 'list[_EDAAny]':
        bc={}
        for name,a in face_map(key).items():
            a=number(a);require(not positive or a>0,"Positive Kelvin")
            for i in nodes[name]:
                i=int(i);require(i not in bc or bc[i]==a,"Conflicting Dirichlet values at shared node");bc[i]=a
        require(bool(bc) or (allow_unanchored_thermal and key=="temperature_k"),"Dirichlet anchor required");return [[i,a] for i,a in sorted(bc.items())]
    electric=fixed("voltage_v");thermal=fixed("temperature_k",True)
    conv,flux=face_map("convection"),face_map("heat_flux_w_m2")
    require(not (set(conv)&set(flux) or (set(conv)|set(flux))&set(p["temperature_k"])),"Conflicting thermal conditions on one face")
    robin=[];neumann=[]
    for name,r in conv.items():
        require(isinstance(r,dict) and set(r)=={"h_w_m2k","ambient_k"},"Convection schema")
        h,ambient=number(r["h_w_m2k"]),number(r["ambient_k"]);require(h>0 and ambient>0,"Convection values")
        robin.extend(dict(face=f,h=h,ambient=ambient) for f in face_sets[name])
    for name,q in flux.items():neumann.extend(dict(face=f,inward_flux=number(q)) for f in face_sets[name])
    require(type(p["analytic_reference"]) is bool,"Boolean analytic_reference")
    clamp=p["clamp_faces"];require(isinstance(clamp,list) and len(clamp)>0 and all(s in face_sets for s in clamp) and len(set(clamp))==len(clamp),"Clamp face list")
    fixed_nodes=sorted({int(i) for s in clamp for i in nodes[s]})
    traction=[]
    for name,u in face_map("traction_pa").items():
        require(isinstance(u,list) and len(u)==3,"Traction vector")
        require(name not in clamp,"Traction and clamp overlap")
        traction.extend(dict(face=f,traction=[number(x) for x in u]) for f in face_sets[name])
    tref=number(p["reference_temperature_k"]);require(tref>0,"Reference Kelvin")
    return dict(v=v,t=t,mat=mat,vol=vol,props=props,ls=ls,layers=layers,extent=extent,w=w,d=d,is_import=is_import,mesh_quality=mesh_quality,face_sets=face_sets,electric=electric,thermal=thermal,conv=conv,flux=flux,robin=robin,neumann=neumann,clamp=clamp,fixed_nodes=fixed_nodes,traction=traction,tref=tref)

@_eda_instrument("simulation_project.solve_project")
def solve_project(p: '_EDAAny') -> 'dict[str, _EDAAny]':
    C=prepare_project(p)
    v,t,mat,vol,props,ls,layers,extent,w,d,is_import,mesh_quality,face_sets,electric,thermal,conv,flux,robin,neumann,clamp,fixed_nodes,traction,tref=(C[k] for k in ("v","t","mat","vol","props","ls","layers","extent","w","d","is_import","mesh_quality","face_sets","electric","thermal","conv","flux","robin","neumann","clamp","fixed_nodes","traction","tref"))
    _,_,_,potential,er,eerr,grad,_=scalar_fem(v,t,props["sigma_s_m"],0.,electric)
    current=-props["sigma_s_m"][:,None]*grad
    joule=props["sigma_s_m"]*np.sum(grad**2,axis=1)
    power=float(joule@vol);external_power=sum(a*er[i] for i,a in electric)
    q=joule+props["heat_w_m3"]
    _,_,_,temp,tr,terr,tgrad,_=scalar_fem(v,t,props["k_w_mk"],q,thermal,robin,neumann)
    require(np.min(temp)>0,"Nonphysical Kelvin simulation")
    def area(f: '_EDAAny') -> 'float':
        a,b,c=v[f];return float(np.linalg.norm(np.cross(b-a,c-a))/2)
    conv_out=sum(r["h"]*area(r["face"])*(np.mean(temp[r["face"]])-r["ambient"]) for r in robin)
    inward=sum(r["inward_flux"]*area(r["face"]) for r in neumann)
    total=float(q@vol)
    def error(a: '_EDAAny',b: '_EDAAny',scale: '_EDAAny') -> '_EDAAny':return abs(a-b)/max(abs(scale),1e-20)
    # A zero-load solution needs an absolute roundoff allowance, derived
    # from the actual stiffness scale rather than an arbitrary percentage.
    characteristic=max(w,d,float(extent[2]))
    electric_noise=128*np.finfo(float).eps*float(props["sigma_s_m"].max())*characteristic*max(abs(a) for _,a in electric)**2
    thermal_noise=128*np.finfo(float).eps*float(props["k_w_mk"].max())*characteristic*float(np.max(np.abs(temp)))
    power_error=error(power,external_power,max(abs(power),abs(external_power),electric_noise/1e-6))
    thermal_error=error(float(tr.sum())+total+inward-conv_out,0.,max(abs(total),abs(inward),abs(conv_out),float(np.abs(tr).sum()),thermal_noise/1e-6))
    require(power_error<=1e-6 and thermal_error<=1e-6,"Conservation gate failed")
    elastic=elasticity(v,t,props["young_pa"],props["poisson"],temp[t].mean(axis=1)-tref,props["alpha_per_k"],[[i,j,0.] for i in fixed_nodes for j in range(3)],traction)
    expected_force=sum((np.array(row["traction"])*area(row["face"]) for row in traction),np.zeros(3))
    force_error=float(np.linalg.norm(np.array(elastic["metrics"]["reaction_n"])+expected_force))
    # Compare absolute resultant to assembled stress scale, including thermal self-equilibrated loads.
    force_scale=max(float(np.linalg.norm(expected_force)),float(np.max(np.abs(props["young_pa"]*props["alpha_per_k"]*(temp[t].mean(axis=1)-tref))))*max(w*d,w*extent[2],d*extent[2]),1e-12)
    require(force_error<=1e-6*force_scale+1e-10,"Mechanical equilibrium gate failed")
    checks={"electrical_power_relative_error":power_error,"electrical_roundoff_allowance_w":electric_noise,"thermal_roundoff_allowance_w":thermal_noise,"heat_balance_relative_error":thermal_error,"mechanical_force_imbalance_n":force_error,"force_scale_n":force_scale,"electrical_residual_a":eerr,"thermal_residual_w":terr,"mechanical_residual_n":elastic["metrics"]["free_residual_n"]}
    references={}
    require(type(p["analytic_reference"]) is bool,"Boolean analytic_reference")
    if p["analytic_reference"]:
        # Homogeneous block exact DC and 1D heat solutions, insulated sides.
        require(not is_import and len(ls)==1 and set(p["voltage_v"])=={"x_min","x_max"} and set(p["temperature_k"])=={"z_min","z_max"} and not conv and not flux,"Analytic reference outside supported domain")
        l=ls[0];lo,hi=map(p["voltage_v"].get,("x_min","x_max"));cold,hot=map(p["temperature_k"].get,("z_min","z_max"))
        height=extent[2];exact_v=lo+(hi-lo)*v[:,0]/w;exact_q=l["sigma_s_m"]*((hi-lo)/w)**2+l["heat_w_m3"]
        exact_t=cold+(hot-cold)*v[:,2]/height+exact_q*v[:,2]*(height-v[:,2])/(2*l["k_w_mk"])
        exact_p=l["sigma_s_m"]*(hi-lo)**2*d*height/w
        def grade(name: '_EDAAny',pred: '_EDAAny',ref: '_EDAAny',scale: '_EDAAny') -> None:
            diff=float(np.max(np.abs(np.asarray(pred)-ref)))
            if scale==0:
                require(diff<=1e-10,f"Zero-reference gate failed: {name}");references[name]={"max_abs_error":diff,"zero_gate_pass":True}
            else:
                value=float(max(0.,100*(1-diff/abs(scale))));require(value>=95,f"95-grade failure: {name}")
                references[name]={"max_abs_error":diff,"normalization_scale":float(abs(scale)),"grade":value}
        grade("potential",potential,exact_v,abs(hi-lo));grade("joule_power",power,exact_p,abs(exact_p))
        grade("temperature_rise",temp,exact_t,max(abs(hot-cold),abs(exact_q)*height**2/(8*l["k_w_mk"])))
        # Uniaxial elastic bar: exact affine nonzero solution for Poisson=0,
        # no thermal strain, bottom fixed and uniform axial top traction.
        if l["alpha_per_k"]==0 and l["poisson"]==0 and clamp==["z_min"] and set(p["traction_pa"])<={"z_max"}:
            force=p["traction_pa"].get("z_max",[0.,0.,0.])
            if force[0]==force[1]==0:
                exact_u=np.zeros_like(v);exact_u[:,2]=force[2]*v[:,2]/l["young_pa"]
                grade("uniaxial_displacement",elastic["field"]["displacements_m"],exact_u,abs(force[2])*height/l["young_pa"])
                grade("uniaxial_von_mises",elastic["field"]["cell_von_mises_pa"],abs(force[2]),abs(force[2]))
    metrics={"nodes":len(v),"tetrahedra":len(t),"volume_m3":float(vol.sum()),"joule_power_w":power,"external_electrical_power_w":external_power,"heat_source_w":total,"convection_out_w":conv_out,"inward_flux_w":inward,"max_temperature_k":float(temp.max()),**elastic["metrics"]}
    g=geo(v,t,material_ids=mat)
    fields=[result(metrics,geometry=g,field={"name":"Electric potential","unit":"V","nodal_values":potential,"cell_current_density_a_m2":current}),result(metrics,geometry=g,field={"name":"Temperature","unit":"K","nodal_values":temp,"cell_heat_flux_w_m2":-props["k_w_mk"][:,None]*tgrad}),result(metrics,geometry=g,field=elastic["field"])]
    return {"metrics":metrics,"verification":checks,"analytic_references":references,"qualification":"not_industry_qualified","fields":fields,"material_ids":mat.tolist(),"joule_w_m3":joule.tolist(),"layers":layers,"mesh_quality":mesh_quality,"geometry_source":"imported_tetrahedra" if is_import else "parametric_layers","boundary_groups":face_sets}

def write_vtu(path: '_EDAAny',solved: '_EDAAny') -> None:
    e=Element("VTKFile",type="UnstructuredGrid",version="0.1",byte_order="LittleEndian")
    g=solved["fields"][0]["geometry"];v=g["vertices_m"];t=g["tetrahedra"]
    piece=SubElement(SubElement(e,"UnstructuredGrid"),"Piece",NumberOfPoints=str(len(v)),NumberOfCells=str(len(t)))
    def data(parent: '_EDAAny',name: '_EDAAny',values: '_EDAAny',typ: 'str'="Float64",components: 'int'=1) -> None:
        a=SubElement(parent,"DataArray",type=typ,Name=name,NumberOfComponents=str(components),format="ascii");a.text=" ".join(map(str,np.asarray(values).ravel()))
    data(SubElement(piece,"Points"),"coordinates_m",v,components=3)
    cells=SubElement(piece,"Cells");data(cells,"connectivity",t,"Int32");data(cells,"offsets",4*np.arange(1,len(t)+1),"Int32");data(cells,"types",np.full(len(t),10),"UInt8")
    point=SubElement(piece,"PointData")
    for f in solved["fields"]:data(point,f["field"]["name"],f["field"]["nodal_values"])
    data(point,"displacement_m",solved["fields"][2]["field"]["displacements_m"],components=3)
    cell=SubElement(piece,"CellData");data(cell,"material_id",solved["material_ids"],"Int32");data(cell,"joule_w_m3",solved["joule_w_m3"]);data(cell,"von_mises_pa",solved["fields"][2]["field"]["cell_von_mises_pa"])
    ElementTree(e).write(path,encoding="utf-8",xml_declaration=True)

@_eda_instrument("simulation_project.write_project")
def write_project(p: '_EDAAny',destination: '_EDAAny',step: 'bool'=False,import_provenance: '_EDAAny'=None) -> '_EDAAny':
    require(not (step and "imported_mesh" in p),"Imported mesh has no exact BRep; STEP export unavailable")
    s=solve_project(p);dest=Path(destination);dest.mkdir(parents=True,exist_ok=False)
    def dump(name: '_EDAAny',obj: '_EDAAny') -> None:(dest/name).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
    dump("project.json",p);dump("results.json",s);write_vtu(dest/"fields.vtu",s)
    if import_provenance is not None:dump("mesh_import_provenance.json",import_provenance)
    scenes=[]
    for f in s["fields"]:
        sc=scene(f["field"]["name"],"PROJECT-3D",f,"3D solid: linear steady FEM, not industry-qualified")
        sc["status"]="computed_project_result";scenes.append(sc)
    (dest/"viewer.html").write_text(html_viewer(scenes))
    if step:
        import cadquery as cq
        solid=cad_solid(s["layers"],p["width_m"],p["depth_m"])
        require(math.isclose(solid.Volume()*1e-9,s["metrics"]["volume_m3"],rel_tol=1e-8),"CAD/FEM volume mismatch")
        cq.exporters.export(solid,str(dest/"geometry.step"))
        imported=cq.importers.importStep(str(dest/"geometry.step"))
        require(math.isclose(imported.val().Volume()*1e-9,s["metrics"]["volume_m3"],rel_tol=1e-8),"STEP roundtrip volume mismatch")
    dump("manifest.json",{x.name:hashlib.sha256(x.read_bytes()).hexdigest() for x in sorted(dest.iterdir())})
    return s

@_eda_instrument("simulation_project.main")
def main() -> None:
    ap=argparse.ArgumentParser(description=__doc__);ap.add_argument("project",type=Path);ap.add_argument("destination",type=Path);ap.add_argument("--step",action="store_true");ap.add_argument("--gmsh",type=Path);ap.add_argument("--length-scale-m",type=float);a=ap.parse_args()
    p=json.loads(a.project.read_text());provenance=None
    if a.gmsh:
        require("imported_mesh" not in p and a.length_scale_m is not None,"Supply Gmsh mesh and explicit coordinate scale, not embedded mesh too")
        p["imported_mesh"],provenance=read_gmsh22(a.gmsh,a.length_scale_m)
    else:require(a.length_scale_m is None,"Coordinate scale requires Gmsh input")
    s=write_project(p,a.destination,a.step,provenance)
    print(json.dumps({k:s[k] for k in ("metrics","verification","analytic_references","qualification")},indent=2))
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
