"""Stream native open-region vector Maxwell FDTD fields and probe spectra."""
from typing import Any as _EDAAny
import math
import numpy as np
from ..spec import require
from ..upgrade073.open_maxwell import solve
from ..upgrade073.reference import grade
DEFAULT={"shape":[56,56,56],"spacing_m":[.00075]*3,"epsilon_r":1.,"mu_r":1.,"conductivity_s_m":0.,"background_er":1.,"background_mr":1.,"pml_cells":9,"target_reflection":1e-7,"courant":.9,"steps":610,"source":{"point":[28,28,28],"component":2,"amplitude":1.,"frequency_hz":10e9,"pulse_width_s":4e-11,"delay_s":1.6e-10},"probes":[{"name":"equator8","point":[36,28,28],"component":2},{"name":"equator13","point":[41,28,28],"component":2},{"name":"axis13","point":[28,28,41],"component":2}],"frequencies_hz":[8e9,10e9,12e9],"frames":8,"anchor_probe":"equator8"}
def validate(c: 'dict[_EDAAny, _EDAAny]') -> None:
    require(type(c) is dict and set(c)==set(DEFAULT),"Maxwell runtime schema")
    require(type(c["shape"]) is list and len(c["shape"])==3 and all(type(n) is int and 18<=n<=96 for n in c["shape"]),"Maxwell shape")
    require(type(c["steps"]) is int and 40<=c["steps"]<=1000 and type(c["frames"]) is int and 2<=c["frames"]<=12 and math.prod(c["shape"])*c["frames"]<=2_500_000,"Maxwell runtime budget")
    require(type(c["anchor_probe"]) is str and c["anchor_probe"] in [p["name"] for p in c["probes"]],"Maxwell anchor probe")
def run(c: '_EDAAny',emit: '_EDAAny',check: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate(c);p={k:v for k,v in c.items() if k not in ("frames","anchor_probe")}
    axes=[(np.arange(n)+.5)*h for n,h in zip(c["shape"],c["spacing_m"])]
    def frame(t: '_EDAAny',fields: '_EDAAny',metrics: '_EDAAny') -> None:
        emit(t,fields,{**metrics,"sampling":"Yee staggered native indices, cell-centre preview; E/H time stagger"},axes=axes)
    r=solve(**p,on_frame=frame,check=check,runtime_stride=max(1,math.ceil(c["steps"]/c["frames"])))
    check()
    homogeneous=all(np.all(np.asarray(c[k])==c[b]) for k,b in (("epsilon_r","background_er"),("mu_r","background_mr"))) and np.all(np.asarray(c["conductivity_s_m"])==0)
    if homogeneous:
        ref=grade(r,c["anchor_probe"],c["background_er"],c["background_mr"])
        require(ref["minimum_grade"]>=95 and max(r["late_probe_fraction"].values())<=.01,"Maxwell independent dipole gate")
    else:ref={"minimum_grade":None,"scope":"Custom material case has no independent reference"}
    return {"status":"completed","cells":math.prod(c["shape"]),"time_s":r["time_s"][-1],"dt_s":r["dt_s"],"reference":ref,"probe_transfer":r["probe_transfer"],"late_probe_fraction":r["late_probe_fraction"],"history":{"time_s":r["time_s"],"energy_j":r["energy_j"],"probe_trace_v_m":r["probe_trace_v_m"]},"scope":"Live open-region 3D vector Yee/PML Maxwell; staggered sample preview, not arbitrary conformal or far-field signoff"}
