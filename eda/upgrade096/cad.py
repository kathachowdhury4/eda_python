"""CAD-to-tetrahedron-to-transient-field bridge, with per-material properties."""
from __future__ import annotations
from typing import Any
import numpy as np
from eda.spec import require
from eda.observability import instrument
from eda.upgrade093.mesh import csg_mesh
from .electrothermal import transient

def _planes(nodes: np.ndarray,boundary: set[int],planes: list[dict[str,Any]],tol: float) -> list[list[float]]:
    fixed={}
    for plane in planes:
        require(set(plane)=={"axis","coordinate","value"} and type(plane["axis"]) is int and 0<=plane["axis"]<=2 and all(np.isfinite(plane[k]) for k in ("coordinate","value")),"CAD boundary plane")
        indices=[i for i in boundary if abs(nodes[i,plane["axis"]]-plane["coordinate"])<=tol]
        require(indices,"Boundary plane did not intersect CAD mesh")
        for i in indices:
            require(i not in fixed or fixed[i]==plane["value"],"Conflicting CAD boundary")
            fixed[i]=plane["value"]
    return [[int(i),float(v)] for i,v in sorted(fixed.items())]

@instrument("upgrade096.cad.electrothermal")
def electrothermal_cad(geometry: dict[str,Any], materials: dict[str,dict[str,float]],
                       voltage_planes: list[dict[str,Any]],thermal_planes: list[dict[str,Any]],
                       controls: dict[str,Any], plane_tolerance: float=1e-8) -> dict[str,Any]:
    require(set(geometry)<={"size","regions","mesh_size","include_background","threads","size_fields"}
            and {"size","regions","mesh_size"}<=set(geometry),"CAD geometry controls")
    require(np.isfinite(plane_tolerance) and 0<plane_tolerance<=geometry["mesh_size"]*.01,"Boundary selection tolerance")
    require(set(controls)<={"ambient","dt","steps","tolerance","max_iterations"},"Thermal controls")
    mesh=csg_mesh(**geometry,order=1,element_budget=100000)
    nodes=np.array(mesh["nodes"]);ids=set(int(i) for face in mesh["boundary"] for i in face)
    require(len(nodes)<=30000,"Coupled FEM node budget")
    require(all(set(v)=={"sigma","conductivity","capacity","alpha"} for v in materials.values()) and set(str(m) for m in mesh["materials"])<=set(materials),"Material property mapping")
    props={k:[materials[str(m)][k] for m in mesh["materials"]] for k in ("sigma","conductivity","capacity","alpha")}
    result=transient(mesh["nodes"],mesh["tets"],_planes(nodes,ids,voltage_planes,plane_tolerance),
                     _planes(nodes,ids,thermal_planes,plane_tolerance),**props,**controls)
    return {**result,"mesh_metrics":mesh["metrics"],"material_ids":mesh["materials"],"geometry_scope":"Native CSG conformal P1 tetrahedra and planar terminal selection"}
