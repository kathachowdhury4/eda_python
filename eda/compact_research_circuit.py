"""Bounded DC resistor-loaded compact research circuit and bias sweep.

One unknown drain/collector node with a fixed gate/base and grounded
source/emitter. Solver uses bracketed load-line root search and rejects
out-of-scope devices/bias, rather than clipping the operating point.
"""
from __future__ import annotations
from typing import Any as _EDAAny
import math
from scipy.optimize import brentq
from .compact_research import MODELS
from .spec import require
from .errors import NumericalError
from .observability import instrument
from .reference_quality import grade_check,grade_checks
from .catalog import hash_value

def _inputs(fid: _EDAAny,voltage: float | int,resistance: float | int,overrides: _EDAAny) -> tuple[_EDAAny, ...]:
    require(fid in MODELS,"Unknown compact research family")
    require(type(voltage) in (float,int) and math.isfinite(voltage) and voltage>0,"Positive finite supply")
    require(type(resistance) in (float,int) and math.isfinite(resistance) and 1<=resistance<=1e8,"Load resistor range")
    m=MODELS[fid];p=m.params(overrides)
    output="vce" if "vce" in p else "vds"
    lower=m.parameters_schema[output][0];upper=min(voltage,m.parameters_schema[output][1])
    require(lower<upper and voltage<=m.parameters_schema[output][1],"Supply outside modeled forward bias range")
    if output=="vce":lower=max(lower,p["vbe"])
    return m,p,output,lower,upper

@instrument("compact_research_load_line")
def solve(fid: _EDAAny,supply_v: _EDAAny,load_ohm: _EDAAny,parameters: _EDAAny=None) -> dict[str, _EDAAny]:
    m,p,out,lo,hi=_inputs(fid,supply_v,load_ohm,parameters)
    def residual(v: _EDAAny) -> _EDAAny:
        i,*_=m.kernel(dict(p,**{out:float(v)}))
        return i-(supply_v-v)/load_ohm
    left,right=residual(lo),residual(hi)
    if not left<=0<=right:raise NumericalError("No bracketed operating point inside forward-bias model scope")
    # Brent method: bounded root, no operation outside validated bias ranges.
    node=lo if left==0 else hi if right==0 else brentq(residual,lo,hi,xtol=1e-13,rtol=1e-14,maxiter=95)
    current,control,charge=m.kernel(dict(p,**{out:node}))
    load_current=(supply_v-node)/load_ohm
    kcl=current-load_current
    require(abs(kcl)<=max(1e-12,1e-8*abs(current)),"Load-line KCL residual")
    gate=p.get("vbe",p.get("vgs"))
    device_power=node*current+gate*control
    resistor_power=(supply_v-node)*load_current
    supplied_power=supply_v*load_current+gate*control
    balance=supplied_power-device_power-resistor_power
    require(abs(balance)<=max(1e-12,1e-8*abs(supplied_power)),"Load-line power balance")
    return {"family_id":fid,"parameters":dict(p,**{out:node}),"load_ohm":load_ohm,"supply_v":supply_v,
            "metrics":{"output_node_v":node,"device_current_a":current,"load_current_a":load_current,
                       "kcl_residual_a":kcl,"device_power_w":device_power,"resistor_power_w":resistor_power,
                       "supplied_power_w":supplied_power,"energy_balance_w":balance,"stored_charge_c":charge},
            "qualification":"research_only_not_exact_release_not_foundry_qualified",
            "solver":"Brent load-line root with 95 iteration cap"}

def validate(fid: _EDAAny,supply_v: _EDAAny,load_ohm: _EDAAny,parameters: _EDAAny=None) -> dict[str, _EDAAny]:
    from .compact_research_reference import oracle
    _,p,out,lo,hi=_inputs(fid,supply_v,load_ohm,parameters)
    actual=solve(fid,supply_v,load_ohm,parameters);m=actual["metrics"]
    # Independent bisection and high precision current oracle.
    for _ in range(90):
        mid=(lo+hi)/2;v=oracle(fid,dict(p,**{out:mid}))["output_current_a"]-(supply_v-mid)/load_ohm
        if v>0:hi=mid
        else:lo=mid
    node=(lo+hi)/2;ref=oracle(fid,dict(p,**{out:node}))
    expected={"output_node_v":node,"device_current_a":ref["output_current_a"],"device_power_w":ref["power_w"],
              "stored_charge_c":ref["stored_charge_c"],"kcl_residual_a":0.,"energy_balance_w":0.}
    checks={k:grade_check(m[k],e,math.isclose(m[k],e,rel_tol=1e-7,abs_tol=1e-12)) for k,e in expected.items()}
    return {"family_id":fid,"passed":all(x["passed"] for x in checks.values()),"grade":grade_checks(checks),
            "checks":checks,"output_hash":hash_value(actual),"qualification":actual["qualification"]}

def sweep(fid: _EDAAny,supply_v: _EDAAny,load_ohm: _EDAAny,control_voltages: _EDAAny,parameters: _EDAAny=None) -> dict[str, _EDAAny]:
    require(isinstance(control_voltages,list) and 2<=len(control_voltages)<=1000,"Bounded bias sweep")
    require(fid in MODELS,"Unknown compact research family")
    p=MODELS[fid].params(parameters);key="vbe" if "vbe" in p else "vgs"
    rows=[]
    for v in control_voltages:
        x=solve(fid,supply_v,load_ohm,dict(p,**{key:v}))
        rows.append({"control_bias_v":v,**x["metrics"]})
    return {"family_id":fid,"points":rows,"qualification":"research_only"}
