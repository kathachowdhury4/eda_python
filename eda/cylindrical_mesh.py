"""Conforming polygonal cylinder and annulus mesh; exact OCC CAD with explicit chord error."""
from typing import Any as _EDAAny
import math, copy, json, hashlib
from pathlib import Path
from collections import Counter
import numpy as np
from .spec import require
from .mesh_import import validate_import
from .simulation_project import DEFAULT, solve_project, write_project

def build(radius_m: '_EDAAny',height_m: '_EDAAny',angular: '_EDAAny',radial: '_EDAAny',axial: '_EDAAny',materials: '_EDAAny',inner_radius_m: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    require(all(type(i) is int and i>0 for i in (angular,radial,axial)) and angular>=3,"Positive mesh subdivisions")
    require(all(type(x) in (float,int) and math.isfinite(x) for x in (radius_m,height_m,inner_radius_m)) and 0<=inner_radius_m<radius_m and height_m>0,"Valid cylinder dimensions")
    require(isinstance(materials,list) and len(materials)==axial and all(isinstance(m,str) and m for m in materials),"Material per axial slab")
    hollow=inner_radius_m>0
    m=(radial+1)*angular if hollow else 1+radial*angular
    ntri=2*angular*radial if hollow else angular*(2*radial-1)
    require(3*axial*ntri<=14400 and (axial+1)*m<=15000,"Mesh budget")
    v=[];tri=[];t=[];labels=[]
    def ix(r: '_EDAAny',a: '_EDAAny') -> '_EDAAny':return r*angular+a%angular if hollow else (0 if r==0 else 1+(r-1)*angular+a%angular)
    for k in range(axial+1):
        z=k*height_m/axial
        if not hollow:v.append([0.,0.,z])
        for r in range(0 if hollow else 1,radial+1):
            rr=inner_radius_m+(radius_m-inner_radius_m)*r/radial
            for a in range(angular):
                th=2*math.pi*a/angular;v.append([rr*math.cos(th),rr*math.sin(th),z])
    for a in range(angular):
        if not hollow:tri.append([0,ix(1,a),ix(1,a+1)])
        for r in range(1 if hollow else 2,radial+1):
            tri.extend([[ix(r-1,a),ix(r,a),ix(r,a+1)],[ix(r-1,a),ix(r,a+1),ix(r-1,a+1)]])
    for k in range(axial):
        for tr in tri:
            a,b,c=[i+k*m for i in sorted(tr)]
            t.extend([[a,b,c,c+m],[a,b,b+m,c+m],[a,a+m,b+m,c+m]]);labels.extend([materials[k]]*3)
    va=np.array(v);ta=np.array(t);det=np.linalg.det(va[ta[:,1:]]-va[ta[:,:1]])
    require(np.all(det!=0),"Degenerate cell")
    neg=det<0;ta[neg]=ta[neg][:,[1,0,2,3]];t=ta.tolist()
    faces=Counter(tuple(sorted(np.delete(c,j).tolist())) for c in ta for j in range(4))
    require(max(faces.values())<=2,"Nonmanifold cell face")
    groups={k:[] for k in ("z_min","z_max","outer")}; 
    if hollow:groups["inner"]=[]
    for f,n in faces.items():
        if n==2:continue
        if all(i<m for i in f):tag="z_min"
        elif all(i>=axial*m for i in f):tag="z_max"
        elif hollow and all(i%m<angular for i in f):tag="inner"
        else:
            require(all(i%m>=ix(radial,0) for i in f),"Interior face leak");tag="outer"
        groups[tag].append(list(f))
    out=dict(vertices_m=v,tetrahedra=t,cell_materials=labels,boundary_groups=groups)
    validate_import(out,sorted(set(materials)))
    return out

def reference_geometry(mesh: '_EDAAny',R: '_EDAAny',H: '_EDAAny',r: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    v=np.array(mesh["vertices_m"]);t=np.array(mesh["tetrahedra"]);vol=float(np.linalg.det(v[t[:,1:]]-v[t[:,:1]]).sum()/6)
    area={k:float(sum(np.linalg.norm(np.cross(v[b]-v[a],v[c]-v[a]))/2 for a,b,c in fs)) for k,fs in mesh["boundary_groups"].items()}
    exact=math.pi*(R*R-r*r)*H
    return dict(mesh_volume_m3=vol,exact_cad_volume_m3=exact,volume_grade=100*max(0.,1-abs(vol-exact)/exact),boundary_area_m2=area)

def fixture(R: 'float'=.002,H: 'float'=.004,n: 'int'=32,radial: 'int'=2,axial: 'int'=4,r: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    l={k:v for k,v in DEFAULT["layers"][0].items() if k!="thickness_m"};l.update(name="solid",poisson=0.,alpha_per_k=0.)
    p={k:copy.deepcopy(v) for k,v in DEFAULT.items() if k not in ("width_m","depth_m","mesh","layers")}
    p.update(name="Cylindrical conductor",materials=[l],imported_mesh=build(R,H,n,radial,axial,["solid"]*axial,r),voltage_v={"z_min":0.,"z_max":.1},traction_pa={"z_max":[0.,0.,1e6]},analytic_reference=False)
    return p

def benchmark(p: '_EDAAny',s: '_EDAAny',R: '_EDAAny',H: '_EDAAny',r: 'float'=0.) -> 'dict[_EDAAny, _EDAAny]':
    l=p["materials"][0];V=.1;k=l["k_w_mk"];sigma=l["sigma_s_m"];q=sigma*(V/H)**2;A=math.pi*(R*R-r*r)
    z=np.asarray(s["fields"][0]["geometry"]["vertices_m"])[:,2]
    checks={"volume":(s["metrics"]["volume_m3"],A*H,A*H),"potential":(s["fields"][0]["field"]["nodal_values"],V*z/H,V),"power":(s["metrics"]["joule_power_w"],q*A*H,q*A*H),"temperature_rise":(np.array(s["fields"][1]["field"]["nodal_values"])-300.,q*z*(H-z)/(2*k),q*H**2/(8*k)),"displacement":(s["fields"][2]["field"]["displacements_m"],np.column_stack([z*0,z*0,z*1e6/l["young_pa"]]),H*1e6/l["young_pa"]),"stress":(s["fields"][2]["field"]["cell_von_mises_pa"],1e6,1e6)}
    out={}
    for name,(a,b,scale) in checks.items():
        err=float(np.max(np.abs(np.asarray(a)-b)));grade=100*max(0.,1-err/scale);require(grade>=95,f"Cylinder reference failed: {name} {grade}");out[name]=dict(grade=grade,max_absolute_error=err,reference_scale=scale)
    return out

def export_cad(R: '_EDAAny',H: '_EDAAny',r: '_EDAAny',dest: '_EDAAny') -> None:
    import cadquery as cq
    w=cq.Workplane("XY").circle(R*1000)
    if r>0:w=w.circle(r*1000)
    solid=w.extrude(H*1000);cq.exporters.export(solid,str(dest))
    expected=math.pi*(R*R-r*r)*H
    imported=cq.importers.importStep(str(dest))
    require(math.isclose(imported.val().Volume()*1e-9,expected,rel_tol=1e-8),"Exact CAD STEP volume failed")

def demo(dest: '_EDAAny',R: 'float'=.002,H: 'float'=.004,n: 'int'=32,r: 'float'=.0005) -> '_EDAAny':
    p=fixture(R,H,n,2,4,r);s=write_project(p,dest)
    dest=Path(dest);export_cad(R,H,r,dest/"geometry.step")
    refs=benchmark(p,s,R,H,r);(dest/"independent_references.json").write_text(json.dumps(refs,indent=2))
    (dest/"manifest.json").write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(dest.iterdir()) if f.name!="manifest.json"},indent=2))
    return refs
