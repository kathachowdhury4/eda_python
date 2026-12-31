"""Offline interactive engineering result viewer. Python prepares validated geometry;
the browser only projects existing fields, never generates physical results."""
from typing import Any as _EDAAny
from pathlib import Path
import json, html, math
from .spec import require, finite_tree
from .catalog import hash_value
from .models import MODELS
TEMPLATE=Path(__file__).with_name("viewer_template.html")
def scene(title: '_EDAAny',family: '_EDAAny',out: '_EDAAny',scope: '_EDAAny',params: '_EDAAny'=None,preview: 'bool'=False) -> 'dict[str, _EDAAny]':
    g=out.get("geometry");require(isinstance(g,dict),"Result has no 3D geometry")
    v=g.get("vertices_m",[]);faces=g.get("surface_triangles",[]);tets=g.get("tetrahedra",[])
    require(3<=len(v)<=100000 and 1<=len(faces)<=200000 and len(tets)<=200000,"Viewer mesh budget")
    require(all(len(p)==3 and all(type(x) in (int,float) and math.isfinite(x) for x in p) for p in v),"Invalid vertex")
    require(all(len(f)==3 and len(set(f))==3 and all(type(i)is int and 0<=i<len(v) for i in f) for f in faces),"Invalid surface indices")
    require(all(len(f)==4 and len(set(f))==4 and all(type(i)is int and 0<=i<len(v) for i in f) for f in tets),"Invalid cell indices")
    fields=[];f=out.get("field")
    if f and not preview:
        values=f.get("nodal_values")
        require(isinstance(values,list) and len(values)==len(v) and all(type(x) in (int,float) and math.isfinite(x) for x in values),"Field and node mismatch")
        fields.append({"name":f["name"],"unit":f["unit"],"values":values})
        # Cell data projected to nodes is not a solver field. Expose only actual nodal values.
    from .visualization_fields import extend_fields
    vectors,streamlines,frames=extend_fields(v,tets,f,out,fields) if not preview else ([],[],[])
    groups=g.get("face_groups",[]);layers=g.get("layers",[])
    require(not groups or (len(groups)==len(faces) and all(type(i)is int and 0<=i<len(layers) for i in groups)),"Invalid layer mapping")
    return {"name":title,"family_id":family,"scope":scope,"status":"geometry_preview_only" if preview else "computed_reference_result","geometry":{"vertices_m":v,"surface_triangles":faces,"tetrahedra":tets,"face_groups":groups,"layers":layers},"fields":fields,"vectors":vectors,"streamlines":streamlines,"frames":frames,"sampling":f.get("sampling","solver nodal data") if f else "geometry only","coordinate_unit":"normalized" if "periodic incompressible DNS" in scope else ("µm" if "dopant concentration" in title.lower() else "mm"),"metrics":out.get("metrics",{}) if not preview else {},"parameters":params or {},"result_hash":hash_value(out),"qualification":"not_qualified"}
def package_assembly() -> '_EDAAny':
    """Parametric geometric demonstration, not a solved multiphysics package."""
    vertices=[];faces=[];groups=[];layers=[]
    def layer(name: '_EDAAny',color: '_EDAAny',explode: '_EDAAny') -> '_EDAAny':
        layers.append({"name":name,"color":color,"explode":explode});return len(layers)-1
    def append(g: '_EDAAny',group: '_EDAAny',offset: 'tuple[_EDAAny, ...]'=(0.,0.,0.)) -> None:
        n=len(vertices);vertices.extend([[v[i]+offset[i] for i in range(3)] for v in g["vertices_m"]]);faces.extend([[n+i for i in t] for t in g["surface_triangles"]]);groups.extend([group]*len(g["surface_triangles"]))
    def box(x: '_EDAAny',y: '_EDAAny',z: '_EDAAny',w: '_EDAAny',d: '_EDAAny',h: '_EDAAny',group: '_EDAAny') -> None:
        v=[[x+i*w,y+j*d,z+k*h] for i,j,k in ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))]
        t=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]]
        append({"vertices_m":v,"surface_triangles":t},group)
    def bump_array(rows: '_EDAAny',cols: '_EDAAny',radius: '_EDAAny',height: '_EDAAny',pitch: '_EDAAny',origin: '_EDAAny',group: '_EDAAny',sides: 'int'=16) -> None:
        # Lower-resolution display tessellation of the exact registered cylindrical
        # contacts. Same radius, centres, height; not an electrical field.
        for j in range(rows):
            for i in range(cols):
                x,y,z=origin; x+=i*pitch;y+=j*pitch
                v=[[x+radius*math.cos(2*math.pi*k/sides),y+radius*math.sin(2*math.pi*k/sides),z+b*height] for b in (0,1) for k in range(sides)]
                v.extend([[x,y,z],[x,y,z+height]])
                t=[]
                for k in range(sides):
                    n=(k+1)%sides;t.extend([[k,n,n+sides],[k,n+sides,k+sides],[2*sides,n,k],[2*sides+1,k+sides,n+sides]])
                append({"vertices_m":v,"surface_triangles":t},group)
    # All dimensions are metres. Layout margins and pitch enforce no overlaps within layer.
    substrate=layer("Organic substrate","#24665a",0);box(0,0,0,.012,.010,.0007,substrate)
    under=layer("Interposer contacts","#cea24d",1)
    bumps=MODELS["D18-F22"].run({"rows":6,"cols":8,"radius":.00018,"height":.0002,"pitch":.0012})
    bump_array(6,8,.00018,.0002,.0012,(.0018,.002,.0007),under)
    interposer=layer("Silicon interposer","#50758f",2);box(.0006,.0006,.0009,.0108,.0088,.0004,interposer)
    rdl=layer("Redistribution traces","#e0b85c",2)
    for j in range(5):box(.001,.001+j*.0018,.0013,.010,.00008,.000025,rdl)
    contacts=layer("Chiplet microbumps","#e4ad49",3)
    c=MODELS["D18-F22"].run({"rows":5,"cols":5,"radius":.00010,"height":.00015,"pitch":.00055})
    places=[(.00145,.0015),(.00625,.0015),(.00145,.0060),(.00625,.0060)]
    for x,y in places:bump_array(5,5,.00010,.00015,.00055,(x+.00025,y+.00025,.001325),contacts)
    die=layer("Logic chiplets","#37a6ae",4);mem=layer("Memory chiplets","#6a7cce",4)
    for i,(x,y) in enumerate(places):box(x,y,.001475,.0034,.0029,.00050,die if i<2 else mem)
    # Decorative but dimensioned metallization stripes, not circuit-layout netlist.
    cap=layer("Top die metallization","#9be0dc",4)
    for i,(x,y) in enumerate(places):
        for j in range(5):box(x+.0002,y+.0002+j*.00048,.001975,.003,.00007,.000025,cap)
    out={"metrics":{"chiplets":4,"interposer_contacts":bumps["metrics"]["bumps"],"chiplet_contacts":4*c["metrics"]["bumps"],"substrate_width_mm":12,"substrate_depth_mm":10},"geometry":{"vertices_m":vertices,"surface_triangles":faces,"face_groups":groups,"layers":layers},"field":None}
    p=scene("Chiplet package • layered assembly","CAD-ASSEMBLY",out,"Illustrative parametric chiplet packaging geometry using model D18-F22 bump arrays. Layer sizes and placement are synthetic; cylinders use a reduced 16-face display mesh; not manufactured or physics-qualified.")
    p["status"]="computed_geometry_only";return p

def gallery() -> 'list[_EDAAny]':
    from .contracts import geometry_stub,DEFAULT_3D
    plans=[
        ("Thermal • layered die","D15-F01",{"heat":1e8,"hot":340.}),
        ("Electrostatic • parallel plates","D14-F13",{}),
        ("Thermoelastic • constrained solid","D15-F14",{"boundary_strain":[.0001,0.,0.]}),
        ("Anisotropic thermal conduction","D15-F03",{}),
        ("Transient thermal • final state","D15-F02",{"heat":1e8,"steps":10}),
        ("3D volume mesh • packaging","D18-F07",{}),
        ("BRep • stacked solid","D18-F03",{})
    ]
    scenes=[]
    for title,fid,p in plans:
        m=MODELS[fid];params=m.parameters(p);out=m.run(params)
        scenes.append(scene(title,fid,out,m.scope,params))
    scenes.append(package_assembly())
    for title,fid,p in [("Maxwell • 3D edge-element field","D14-F01",{"n":4}),("Navier–Stokes • projected vortex flow","D15-F09",{}),("Orthotropic • affine displacement","D15-F15",{"strain":[.0001,0.,0.],"angle":30.})]:
        m=MODELS[fid];params=m.parameters(p);out=m.run(params);scenes.append(scene(title,fid,out,m.scope,params))
    from .mesh_solver import electrothermal_demo
    coupled=electrothermal_demo(n=5,voltage=.3)
    for key,title,fid in [("electric","Coupled • current conduction","D14-F13"),("thermal","Coupled • Joule heating","D15-F19"),("mechanical","Coupled • thermal deformation","D15-F14")]:
        scenes.append(scene(title,fid,coupled[key],coupled["scope"],{"n":5,"voltage":.3}))
    from .fluid3d import navier_stokes_3d
    fluid=navier_stokes_3d(n=8)
    scenes.append(scene("3D CFD • periodic vortex flow","D15-F09",fluid,fluid["scope"],{"n":8}))
    from .enterprise_fem import transient_heat,nonlinear_electrothermal,structural_modes,adaptive_heat
    from .geometry import mesh
    import numpy as np
    v,t,*_=mesh(.003,.003,[dict(name="silicon",thickness=.003,conductivity=20.)],3,3,3)
    low=np.where(v[:,2]==0)[0];high=np.where(v[:,2]==.003)[0]
    bc=[[int(i),300.] for i in low]+[[int(i),350.] for i in high]
    extra=[
      ("Transient FEM • heat pulse","D15-F02",transient_heat(v,t,20.,2e6,1e7,300.,bc,dt=.005,steps=10,store_frames=True),"General 3D implicit heat FEM, constant materials, source and prescribed temperature faces."),
      ("Nonlinear FEM • electrothermal feedback","D15-F19",nonlinear_electrothermal(n=4),"Two-way 3D temperature-dependent electrical conductivity and heat solve; converged residual and Joule balance."),
      ("Structural FEM • natural vibration","D15-F14",structural_modes(v,t,1e11,.27,2330.,[[int(i),j] for i in low for j in range(3)],modes=4),"3D tetrahedral small-strain eigenmodes; clamped bottom face, normalized first mode."),
      ("Adaptive FEM • local refinement","D18-F09",adaptive_heat(v,t,20.,1e7,bc,6),"Local conforming edge refinement and thermal residual/flux-jump estimator, not certified error bounds.")
    ]
    for title,fid,out,scope in extra:scenes.append(scene(title,fid,out,scope))
    from .cfd_bio_bridge import microchannel,dopant_diffusion,bio_cad_scene
    for title,fid,out in [("CFD Flow3D • liquid-cooled microchannel","CFD-PORT-01",microchannel()),("Bio FVM • dopant concentration","BIO-PORT-01",dopant_diffusion(n=16,steps=32)),("Bio CAD • silicon die mass properties","BIO-PORT-02",bio_cad_scene()),("CFD Flow3D • curved coolant pipe","CFD-PORT-02",microchannel(shape="pipe",heat=False)),("CFD Flow3D • Venturi coolant channel","CFD-PORT-03",microchannel(shape="venturi",heat=False))]:
        x=scene(title,fid,out,out["scope"]); x["status"]="computed_reference_result" if out.get("field") else "computed_geometry_only";scenes.append(x)
    preview=geometry_stub(DEFAULT_3D)
    scenes.append(scene("3D adapter • unsolved preview","STUB",preview,preview["message"],DEFAULT_3D,preview=True))
    return scenes
def html_viewer(scenes: '_EDAAny') -> '_EDAAny':
    require(isinstance(scenes,list) and 1<=len(scenes)<=32,"Scene limit")
    encoded=json.dumps(scenes,ensure_ascii=False,allow_nan=False,separators=(",",":")).replace("<","\\u003c").replace(">","\\u003e").replace("&","\\u0026")
    return TEMPLATE.read_text().replace("/* WEBGL_RENDERER */", TEMPLATE.with_name("webgl_renderer.js").read_text()).replace("/* SCENE_JSON */",encoded)
