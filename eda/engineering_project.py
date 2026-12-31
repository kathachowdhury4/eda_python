"""Unified original geometry-to-solver-to-export project CLI.
All analyses use explicit SI units, fail-closed project schemas, and scoped verification.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
import argparse,copy,hashlib,json,math
from pathlib import Path
from .spec import require
from . import simulation_project as steady,transient_project as transient,nonlinear_structural_project as nonlinear
from . import coupled_nonlinear_project as coupled,electrostatic_project as electrostatic,structural_dynamics_project as dynamics
from . import cylindrical_mesh as cylinder, radiation_thermal_project as radiation, frustum_mesh as taper, maxwell_cavity_project as maxwell, thermal_contact_project as contact, harmonic_project as harmonic, elastoplastic_project as plastic, modal_project as modal, orthogonal_mesh as orthogonal, orthogonal_reference as orthoref, frictionless_contact_project as mechanical_contact, rounded_rectangle_mesh as fillet, magnetostatic_project as magnetic, conjugate_cooling_project as cooling, duct_flow_project as duct, maxwell_driven_project as driven, waveguide_project as guide, polygon_extrusion_mesh as polygon, eddy_current_project as eddy, pressure_cooling_project as pressure_cooling, quadratic_thermal_project as quadratic_thermal
from .viewer import scene,html_viewer
from . import advanced_mesh_project as advanced_mesh
from . import mesh_material029 as mm029
def compile_geometry(spec: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(isinstance(spec,dict) and set(spec)=={"geometry","project","analysis","controls"},"Engineering project schema")
    p=copy.deepcopy(spec["project"]);g=spec["geometry"]
    require(isinstance(g,dict) and "kind" in g,"Geometry kind")
    if g["kind"]=="embedded":
        require(set(g)=={"kind"},"Embedded geometry schema");return p,None
    if g["kind"]=="box_union":
        require(set(g)=={"kind","boxes","max_cell_m","minimum_geometry_grade"} and "imported_mesh" not in p,"Box union geometry schema")
        source={k:g[k] for k in ("boxes","max_cell_m")};m=orthogonal.build(source);r=orthoref.verification(source,m)
        require(95<=g["minimum_geometry_grade"]<=100 and r["volume_grade"]>=g["minimum_geometry_grade"],"Orthogonal mesh fails geometric reference")
        p["imported_mesh"]=m;return p,r
    if g["kind"]=="rounded_rectangle":
        require(set(g)=={"kind","width_m","depth_m","height_m","fillet_radius_m","corner_segments","radial","axial","axial_materials","minimum_geometry_grade"} and "imported_mesh" not in p,"Rounded rectangle geometry schema")
        args=tuple(g[k] for k in ("width_m","depth_m","height_m","fillet_radius_m","corner_segments"));m=fillet.build(*args,g["radial"],g["axial"],g["axial_materials"]);r=fillet.verification(m,*args)
        require(95<=g["minimum_geometry_grade"]<=100 and r["volume_grade"]>=g["minimum_geometry_grade"],"Fillet mesh fails geometric reference")
        p["imported_mesh"]=m;return p,r
    if g["kind"]=="polygon_extrusion":
        require(set(g)=={"kind","outer_m","holes_m","height_m","refinement","axial","axial_materials","minimum_geometry_grade"} and "imported_mesh" not in p,"Polygon extrusion schema")
        m=polygon.build(*(g[k] for k in ("outer_m","holes_m","height_m","refinement","axial","axial_materials")));r=polygon.verification(m,g["outer_m"],g["holes_m"],g["height_m"])
        require(95<=g["minimum_geometry_grade"]<=100 and r["volume_grade"]>=g["minimum_geometry_grade"],"Polygon geometry grade")
        p["imported_mesh"]=m;return p,r
    if g["kind"]=="frustum":
        require(set(g)=={"kind","bottom_radius_m","top_radius_m","inner_ratio","height_m","angular","radial","axial","axial_materials","minimum_geometry_grade"} and "imported_mesh" not in p,"Frustum geometry schema")
        args=(g["bottom_radius_m"],g["top_radius_m"],g["height_m"])
        m=taper.frustum(*args,g["angular"],g["radial"],g["axial"],g["axial_materials"],g["inner_ratio"])
        r=taper.verification(m,*args,g["inner_ratio"])
        require(95<=g["minimum_geometry_grade"]<=100 and r["volume_grade"]>=g["minimum_geometry_grade"],"Tapered mesh fails geometric accuracy")
        p["imported_mesh"]=m;return p,r
    require(g["kind"] in ("cylinder","annulus") and set(g)=={"kind","radius_m","inner_radius_m","height_m","angular","radial","axial","axial_materials","minimum_geometry_grade"},"Cylinder geometry schema")
    require("imported_mesh" not in p and (g["kind"]=="annulus")==bool(g["inner_radius_m"]),"Geometry conflict")
    m=cylinder.build(g["radius_m"],g["height_m"],g["angular"],g["radial"],g["axial"],g["axial_materials"],g["inner_radius_m"])
    r=cylinder.reference_geometry(m,g["radius_m"],g["height_m"],g["inner_radius_m"])
    require(95<=g["minimum_geometry_grade"]<=100 and r["volume_grade"]>=g["minimum_geometry_grade"],"Curved mesh fails requested geometric accuracy")
    p["imported_mesh"]=m
    return p,r
@_eda_instrument("engineering_project.execute")
def execute(spec: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    p,geom=compile_geometry(spec);a=spec["analysis"];d=spec["controls"];dest=Path(dest)
    require(not dest.exists(),"Destination must not exist")
    if a=="steady":
        require(d=={},"Steady controls");s=steady.write_project(p,dest)
    elif a=="transient":s=transient.write_transient(p,d,dest)
    elif a=="nonlinear":s=nonlinear.write_project(p,d,dest)
    elif a=="coupled_nonlinear":
        require(set(d)=={"thermal","mechanical"},"Coupled controls");s=coupled.export(p,d["thermal"],d["mechanical"],dest)
    elif a=="electrostatic":
        require(set(d)=={"permittivity","ports","voltages"},"Electrostatic controls");s=electrostatic.export(p,**d,dest=dest)
    elif a in ("anisotropic_thermal","adaptive_thermal","hexa_thermal","prism_thermal","card_thermal","mesh_partition"):
        s={"anisotropic_thermal":advanced_mesh.anisotropic,"adaptive_thermal":advanced_mesh.adaptive,"hexa_thermal":advanced_mesh.hexa,"prism_thermal":mm029.prism,"card_thermal":mm029.card_thermal,"mesh_partition":mm029.partition_project}[a](p,d);dest.mkdir(parents=True)
        (dest/"results.json").write_text(json.dumps(s,indent=2,allow_nan=False))
        sc=scene(a.replace("_"," ").title(),"ENGINEERING-3D",s["field"],"Scoped steady thermal solver");sc["status"]="computed_project_result";(dest/"viewer.html").write_text(html_viewer([sc]))
    elif a in ("dynamics","radiation","maxwell_cavity","thermal_contact","harmonic","elastoplastic","modal","frictionless_contact","magnetostatic","conjugate_cooling","duct_flow","maxwell_driven","waveguide","eddy_current","pressure_cooling","quadratic_thermal"):
        s={"dynamics":dynamics,"radiation":radiation,"maxwell_cavity":maxwell,"thermal_contact":contact,"harmonic":harmonic,"elastoplastic":plastic,"modal":modal,"frictionless_contact":mechanical_contact,"magnetostatic":magnetic,"conjugate_cooling":cooling,"duct_flow":duct,"maxwell_driven":driven,"waveguide":guide,"eddy_current":eddy,"pressure_cooling":pressure_cooling,"quadratic_thermal":quadratic_thermal}[a].solve(p,d);dest.mkdir(parents=True)
        (dest/"results.json").write_text(json.dumps(s,indent=2,allow_nan=False))
        sc=scene({"dynamics":"Structural dynamics","radiation":"Radiative thermal field","maxwell_cavity":"Electromagnetic cavity mode","thermal_contact":"Layer thermal contact","harmonic":"Structural harmonic response","elastoplastic":"Elastoplastic solid","modal":"Structural vibration modes","frictionless_contact":"Rigid-plane mechanical contact","magnetostatic":"Magnetic scalar potential","conjugate_cooling":"Conjugate heat transfer","duct_flow":"Laminar duct velocity","maxwell_driven":"Driven electromagnetic field","waveguide":"Rectangular-waveguide port mode","eddy_current":"Conductive AC skin diffusion","pressure_cooling":"Pressure-driven conjugate cooling","quadratic_thermal":"Quadratic tetrahedral heat conduction"}[a],"ENGINEERING-3D",s["field"],{"dynamics":"Small strain linear dynamics","radiation":"Gray radiation to prescribed ambient","maxwell_cavity":"PEC cavity edge-element eigenmodes","thermal_contact":"Matching planar interfaces with temperature discontinuity","harmonic":"Small-strain damped linear structural frequency response","elastoplastic":"Small-strain isotropic hardening J2 plasticity","modal":"Consistent-mass linear structural eigenmodes","frictionless_contact":"Small-strain unilateral contact with rigid planar stop","magnetostatic":"Source-free linear magnetostatics with prescribed MMF ports","conjugate_cooling":"Low-Peclet conduction and prescribed axial plug flow","duct_flow":"Fully developed laminar rectangular duct momentum solution","maxwell_driven":"Lossy PEC cavity with volume-current excitation","waveguide":"Rectangular TE10 FEM port and lossless same-section dielectric-layer scattering","eddy_current":"Homogeneous planar slab with tangential prescribed AC field; magnetoquasistatic scalar diffusion","pressure_cooling":"Fully developed laminar duct momentum coupled to solid-fluid thermal advection and diffusion","quadratic_thermal":"Conforming straight-sided quadratic tetrahedral conduction with prescribed thermal ports"}[a]);sc["status"]="computed_project_result";(dest/"viewer.html").write_text(html_viewer([sc]))
    else:raise ValueError("Unknown analysis")
    (dest/"engineering_project.json").write_text(json.dumps(spec,indent=2,allow_nan=False))
    if geom:
        g=spec["geometry"]
        if g["kind"]=="box_union":
            orthogonal.step_export({k:g[k] for k in ("boxes","max_cell_m")},p["imported_mesh"],dest/"geometry.step")
            orthogonal.write_gmsh(p["imported_mesh"],dest/"geometry.msh")
        elif g["kind"]=="rounded_rectangle":fillet.export_step(*(g[k] for k in ("width_m","depth_m","height_m","fillet_radius_m","corner_segments")),dest/"geometry.step")
        elif g["kind"]=="polygon_extrusion":
            polygon.export_step(g["outer_m"],g["holes_m"],g["height_m"],dest/"geometry.step")
            orthogonal.write_gmsh(p["imported_mesh"],dest/"geometry.msh")
        elif g["kind"]=="frustum":taper.export_step(g["bottom_radius_m"],g["top_radius_m"],g["height_m"],g["inner_ratio"],dest/"geometry.step")
        else:cylinder.export_cad(g["radius_m"],g["height_m"],g["inner_radius_m"],dest/"geometry.step")
        (dest/"geometry_verification.json").write_text(json.dumps(geom,indent=2,allow_nan=False))
    (dest/"manifest.json").write_text(json.dumps({f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(dest.iterdir()) if f.name!="manifest.json"},indent=2))
    return s
@_eda_instrument("engineering_project.main")
def main(args: '_EDAAny'=None) -> None:
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("project",type=Path);p.add_argument("output",type=Path);a=p.parse_args(args)
    s=execute(json.loads(a.project.read_text()),a.output);print(json.dumps({"analysis":json.loads(a.project.read_text())["analysis"],"artifact_count":len(list(a.output.iterdir())),"qualification":"not_industry_qualified"}))
if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
