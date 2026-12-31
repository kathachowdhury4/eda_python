"""Transient two-way electrothermal followed by finite-strain thermoelastic equilibrium.
One-way thermal-to-mechanical coupling; fixed reference mesh, no geometry feedback.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import json,hashlib
from pathlib import Path
import numpy as np
from .transient_project import solve_transient
from .nonlinear_structural_project import solve_nonlinear,write_vtu as write_mechanical
from .simulation_project import write_vtu
from .viewer import scene,html_viewer
from .spec import require

@_eda_instrument("coupled_nonlinear_project.solve")
def solve(p: '_EDAAny',transient: '_EDAAny',mechanical: '_EDAAny') -> 'dict[str, _EDAAny]':
    e=solve_transient(p,transient)
    temp=e["fields"][1]["field"]["nodal_values"]
    m=solve_nonlinear(p,mechanical,temp)
    require(e["fields"][0]["geometry"]["vertices_m"]==m["undeformed"]["geometry"]["vertices_m"],"Coupled mesh mismatch")
    return {"electrothermal":e,"nonlinear_mechanical":m,"coupling":"two-way electrothermal; final one-way finite-strain thermoelastic","qualification":"not_industry_qualified"}

def export(p: '_EDAAny',transient: '_EDAAny',mechanical: '_EDAAny',dest: '_EDAAny') -> '_EDAAny':
    s=solve(p,transient,mechanical);d=Path(dest);d.mkdir(parents=True,exist_ok=False)
    def dump(n: '_EDAAny',data: '_EDAAny') -> None:(d/n).write_text(json.dumps(data,indent=2,allow_nan=False))
    dump("project.json",p);dump("transient.json",transient);dump("mechanical.json",mechanical);dump("results.json",s)
    write_vtu(d/"electrothermal.vtu",s["electrothermal"])
    m=s["nonlinear_mechanical"];write_mechanical(d/"deformed.vtu",m,"deformed")
    scenes=[scene(f["field"]["name"],"COUPLED-3D",f,"Reference configuration; computed simulation") for f in s["electrothermal"]["fields"][:2]]
    scenes.append(scene("Finite-strain displacement","COUPLED-3D",m["deformed"],"Deformed geometry; computed simulation"))
    for sc in scenes:sc["status"]="computed_project_result"
    (d/"viewer.html").write_text(html_viewer(scenes))
    dump("manifest.json",{f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(d.iterdir())})
    return s
