"""Independent closed-form reference for a nonrectangular extruded L-prism.
All tests use known CAD dimensions, not computed mesh volume as the reference.
"""
from typing import Any as _EDAAny
import copy
import numpy as np
from .simulation_project import DEFAULT,solve_project
from .orthogonal_mesh import build
from .spec import require

GEOMETRY={"boxes":[{"min_m":[0,0,0],"max_m":[.002,.001,.002],"material":"solid"},{"min_m":[0,.001,0],"max_m":[.001,.002,.002],"material":"solid"}],"max_cell_m":.00025}

def parameters(m: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    p={k:copy.deepcopy(v) for k,v in DEFAULT.items() if k not in ("width_m","depth_m","mesh","layers")}
    l={k:v for k,v in DEFAULT["layers"][0].items() if k!="thickness_m"};l.update(name="solid",alpha_per_k=0.,poisson=0.)
    p.update(name="L-section conductor",materials=[l],imported_mesh=m,voltage_v={"z_min":0.,"z_max":.1},traction_pa={"z_max":[0.,0.,1e6]},analytic_reference=False)
    return p

def benchmark(p: '_EDAAny',s: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    # Applicable solely to the supplied L-prism benchmark and known dimensions/properties.
    expected=parameters(p["imported_mesh"])
    require(p==expected and p["imported_mesh"]==build(GEOMETRY),"Reference only applies to fixed L-prism geometry, material and boundary conditions")
    v=np.array(s["fields"][0]["geometry"]["vertices_m"]);z=v[:,2]
    H=.002;A=3e-6;sigma=20000.;k=20.;V=.1;q=sigma*(V/H)**2
    want={"volume_m3":(s["metrics"]["volume_m3"],A*H,A*H),
          "potential_v":(s["fields"][0]["field"]["nodal_values"],V*z/H,V),
          "power_w":(s["metrics"]["joule_power_w"],q*A*H,q*A*H),
          "temperature_rise_k":(np.array(s["fields"][1]["field"]["nodal_values"])-300.,q*z*(H-z)/(2*k),q*H**2/(8*k)),
          "axial_displacement_m":(s["fields"][2]["field"]["displacements_m"],np.column_stack([z*0,z*0,z*1e6/1e11]),H*1e6/1e11),
          "von_mises_pa":(s["fields"][2]["field"]["cell_von_mises_pa"],1e6,1e6)}
    out={}
    for k,(a,b,scale) in want.items():
        e=float(np.max(np.abs(np.asarray(a)-b)));g=max(0.,100*(1-e/scale));require(g>=95,f"Independent L-prism reference failed: {k} {g}")
        out[k]={"max_absolute_error":e,"reference_scale":scale,"grade":g}
    return out
if __name__=="__main__":
    import json
    p=parameters(build(GEOMETRY));s=solve_project(p)
    print(json.dumps({"metrics":s["metrics"],"references":benchmark(p,s),"mesh_quality":s["mesh_quality"]},indent=2))
