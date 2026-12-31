"""CFD-style three-level solver selection gate for electrothermal projects."""
from typing import Any as _EDAAny
import copy,math,time
import numpy as np
from scipy.interpolate import RegularGridInterpolator
from ..spec import require
from .electrothermal import run,validate

def study(config: '_EDAAny',levels: 'tuple[_EDAAny, ...]'=(1,2,3),tolerance: 'float | int'=.05) -> 'dict[str, _EDAAny]':
    require(type(levels) in (list,tuple) and len(levels)==3 and all(type(x) is int and x>=1 for x in levels) and levels[0]<levels[1]<levels[2],"Three distinct integer refinements")
    require(type(tolerance) in (float,int) and 0<tolerance<=.05,"Convergence tolerance")
    outputs=[];rows=[];started=time.perf_counter()
    for factor in levels:
        c=copy.deepcopy(config);c["shape"]=[n*factor for n in config["shape"]]
        c["initial_dt_s"]=config["initial_dt_s"]/factor;c["time_error_K"]=config["time_error_K"]/factor
        c["frame_count"]=1;validate(c)
        r=run(c);outputs.append((c,r));h=r["history"][-1]
        rows.append({"factor":factor,"cells":r["cells"],"shape":r["shape"],"current_A":h["current_A"],"maximum_temperature_K":h["maximum_K"],"accepted_steps":r["accepted_steps"],"elapsed_s":r["elapsed_s"],"thermal_balance":h["thermal_balance"]})
    def compare(a: '_EDAAny',b: '_EDAAny') -> 'dict[str, _EDAAny]':
        ca,ra=a;cb,rb=b
        ax=[(np.arange(n)+.5)*L/n for n,L in zip(ca["shape"],ca["size_m"])]
        bx=[(np.arange(n)+.5)*L/n for n,L in zip(cb["shape"],cb["size_m"])]
        query=np.stack(np.meshgrid(*bx,indexing="ij"),axis=-1)
        x=RegularGridInterpolator(ax,ra["final_temperature_K"],bounds_error=False,fill_value=None)(query)
        y=rb["final_temperature_K"];scale=max(float(np.max(abs(y-cb["ambient_K"]))),.001)
        temp=float(np.max(abs(x-y)))/scale
        i0=ra["history"][-1]["current_A"];i1=rb["history"][-1]["current_A"]
        current=abs(i0-i1)/max(abs(i1),1e-12)
        return {"normalized_temperature_difference":temp,"normalized_current_difference":current,"maximum":max(temp,current)}
    a,b=compare(outputs[0],outputs[1]),compare(outputs[1],outputs[2])
    # A decreasing successive difference is necessary, not sufficient, for
    # admitting an upgraded mesh. A zero-difference exact constant is allowed.
    passed=b["maximum"]<=tolerance and b["maximum"]<=a["maximum"]+1e-10
    return {"rows":rows,"coarse_medium":a,"medium_fine":b,"tolerance":tolerance,"grade":100*max(0.,1-b["maximum"]),"released":passed,"selected_factor":levels[2] if passed else None,"elapsed_s":time.perf_counter()-started,"scope":"Same-equation mesh/time convergence gate; no independent physical accuracy claim"}
