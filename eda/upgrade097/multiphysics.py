"""Couple transient electrical/thermal FEM to 3D small-strain mechanical stress."""
from __future__ import annotations
from typing import Any
import numpy as np
from eda.spec import require
from eda.observability import instrument
from eda.mesh_solver import elasticity
from eda.upgrade096.electrothermal import transient
from eda.upgrade096.cad import electrothermal_cad

def _mechanics(coupled: dict[str,Any],mechanical: dict[str,Any]) -> dict[str,Any]:
    require({"young","poisson","alpha","reference_k","dirichlet"}<=set(mechanical)
            and set(mechanical)<={"young","poisson","alpha","reference_k","dirichlet","tractions","body_force"},"Mechanical parameters")
    v=coupled["vertices"];t=coupled["tetrahedra"]
    temp=np.asarray(coupled["temperature_k"])
    delta=temp[np.asarray(t)].mean(axis=1)-mechanical["reference_k"]
    parameters={k:value for k,value in mechanical.items() if k!="reference_k"}
    return elasticity(v,t,delta_t=delta.tolist(),**parameters)

@instrument("upgrade097.multiphysics.solve")
def solve(electrothermal: dict[str,Any],mechanical: dict[str,Any],native_cad: bool=False) -> dict[str,Any]:
    coupled=electrothermal_cad(**electrothermal) if native_cad else transient(**electrothermal)
    stress=_mechanics(coupled,mechanical)
    return {"status":"PASS","electrothermal":coupled,"mechanical":stress,
            "scope":"Two-way electrical-thermal feedback followed by one-way small-strain mechanical response; no contact or plasticity"}

def scenes(result: dict[str,Any]) -> list[dict[str,Any]]:
    """Expose actual computed nodal fields using the existing interactive viewer."""
    from eda.viewer import scene
    thermal=result["electrothermal"];mechanical=result["mechanical"]
    geometry=mechanical["geometry"];scope=result["scope"]
    return [
        scene("Electrical potential","U097-ELECTRIC",{"geometry":geometry,"field":{"name":"Potential","unit":"V","nodal_values":thermal["voltage_v"]}},scope),
        scene("Transient temperature","U097-THERMAL",{"geometry":geometry,"field":{"name":"Temperature","unit":"K","nodal_values":thermal["temperature_k"]}},scope),
        scene("Mechanical displacement","U097-MECHANICAL",mechanical,scope),
    ]
