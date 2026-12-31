"""Additional 3D scale and native-CAD manufactured evidence; no PDK claim."""
from __future__ import annotations
from math import pi
from pathlib import Path
from typing import Any
import numpy as np
from eda.artifacts import atomic_json
from eda.upgrade096.hpc import poisson
from eda.upgrade096.cad import electrothermal_cad

def large_grid() -> dict[str,Any]:
    result=poisson([160,160,160],[1.,2.,4.],screen=.5,memory_budget_mb=512)
    return {**result,"passed":result["status"]=="PASS" and result["manufactured_relative_error"]<1e-8,
            "scope":"4,096,000 spatial DOFs, not 4,000,000 distinct catalogue models"}

def _box(center: list[float],half_size: list[float]) -> dict[str,Any]:
    return {"kind":"box","center":center,"half_size":half_size,"rotation":np.eye(3).tolist()}

def _terminals(axis: int) -> list[dict[str,Any]]:
    return [{"axis":axis,"coordinate":0.,"value":0.},{"axis":axis,"coordinate":1.,"value":1.}]

def two_materials() -> dict[str,Any]:
    geometry={"size":[1.]*3,"regions":[{"material":1,"solid":_box([.5]*3,[.5]*3)},
              {"material":2,"solid":_box([.75,.5,.5],[.25,.5,.5])}],"mesh_size":.23}
    mats={"1":{"sigma":2.,"conductivity":1.,"capacity":4.,"alpha":0.},
          "2":{"sigma":4.,"conductivity":1.,"capacity":4.,"alpha":0.}}
    result=electrothermal_cad(geometry,mats,_terminals(0),[{"axis":2,"coordinate":0.,"value":300.}],{"steps":2})
    expected=1/(.5/2+.5/4);computed=result["history"][-1]["joule_power_w"]
    error=abs(computed-expected)/expected
    return {"passed":error<1e-7 and result["mesh_metrics"]["interface_faces"]>0,
            "reference_w":expected,"computed_w":computed,"relative_error":error,
            "mesh":result["mesh_metrics"],"conservation":result["history"][-1]}

def nonconvex_cad() -> dict[str,Any]:
    hole={"kind":"cylinder","center":[.5]*3,"radius":.2,"half_height":.7,"rotation":np.eye(3).tolist()}
    solid={"kind":"difference","left":_box([.5]*3,[.5]*3),"right":hole}
    geometry={"size":[1.]*3,"regions":[{"material":1,"solid":solid}],"mesh_size":.16}
    mats={"1":{"sigma":2.,"conductivity":1.,"capacity":4.,"alpha":0.}}
    result=electrothermal_cad(geometry,mats,_terminals(2),[{"axis":2,"coordinate":0.,"value":300.}],{"steps":2})
    expected=2*(1-pi*.2**2);computed=result["history"][-1]["joule_power_w"]
    error=abs(computed-expected)/expected
    return {"passed":error<.015,"reference_w":expected,"computed_w":computed,"relative_error":error,
            "mesh":result["mesh_metrics"],"conservation":result["history"][-1]}

def main() -> int:
    report={"grid":large_grid(),"heterogeneous_cad":two_materials(),"nonconvex_cad":nonconvex_cad()}
    report["passed"]=all(r["passed"] for r in report.values())
    atomic_json(Path("reports/upgrade096/scale_and_cad.json"),report,indent=2)
    return 0 if report["passed"] else 1

if __name__=="__main__":
    raise SystemExit(main())
