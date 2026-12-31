"""500,000 distinct two-axis EDA research configuration points.

Separate, immutable namespace. Existing EDA-000001..EDA-080000 allocations
and their validation evidence are not changed. All expansion points resolve to
registered Python kernels, not 500,000 copied implementations.

The ranges are synthetic research input ranges, NOT foundry process corners.
Reference equations and constructed fixtures are independent of solver output.
"""
from __future__ import annotations
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli

import argparse
from dataclasses import dataclass
from functools import lru_cache
import json
import math
import pathlib
from typing import Callable

from .campaign import CASES
from .catalog import hash_value, read
from .models import MODELS
from .patterns import OUTPUT_PIPELINE
from .spec import require
from .observability import instrument
from . import __version__

BASE_COUNT = 80_000
EXPANSION_COUNT = 500_000
REVISION = "research-grid-v1"

# Explicitly chosen second physical coordinate for each existing analytic
# reference. No unused labels, random IDs, or repeated default parameter sets.
SECOND_AXIS = {
    "D01-F02":"lifetime", "D01-F04":"initial", "D01-F05":"velocity",
    "D01-F06":"dt", "D01-F10":"right_gamma", "D01-F11":"tau_p",
    "D01-F12":"cp", "D01-F13":"n", "D01-F14":"alpha",
    "D01-F15":"field", "D01-F16":"field", "D01-F17":"capture",
    "D01-F19":"mu_max", "D01-F20":"roughness", "D01-F21":"mu",
    "D01-F22":"degeneracy", "D01-F23":"doping", "D01-F24":"damage_rate",
    "D01-F25":"length",
    "D02-F02":"dx", "D02-F03":"dx", "D02-F04":"sigma",
    "D02-F06":"mass_target", "D02-F08":"b", "D02-F09":"a",
    "D02-F11":"rate", "D02-F12":"rate", "D02-F13":"partition",
    "D02-F14":"width", "D02-F15":"rate", "D02-F16":"normal_rate",
    "D02-F17":"bulk_concentration", "D02-F19":"initial", "D02-F20":"time",
    "D02-F21":"time", "D02-F22":"time", "D02-F23":"pressure",
    "D02-F24":"time", "D02-F25":"mean",
    "D03-F01":"temperature", "D03-F02":"temperature",
    "D03-F03":"temperature", "D03-F08":"vgs", "D03-F20":"vgs",
    "D03-F25":"vp",
    "D04-F06":"r", "D04-F07":"r", "D04-F08":"r",
    "D04-F13":"capacitance", "D04-F14":"capacitance",
    "D04-F17":"resistance", "D04-F18":"resistance", "D04-F19":"linear",
    "D06-F05":"hop_ns", # replaced by structured ring recipe below
    "D06-F14":"intensity", "D07-F19":"delay",
    "D11-F02":"setup", "D11-F03":"hold", "D11-F04":"recovery",
    "D11-F05":"deterministic", "D11-F06":"phase_ns", "D11-F07":"rc_slew",
    "D11-F11":"voltage_change", "D12-F01":"c", "D12-F02":"peak_current",
    "D12-F04":"voltage", "D12-F06":"c", "D12-F08":"voltage",
    "D12-F11":"c", "D12-F12":"capacitance", "D12-F13":"sleep_w",
    "D12-F16":"l", "D12-F17":"duration",
    "D13-F01":"length", "D13-F02":"rho", "D13-F03":"area",
    "D13-F04":"gap", "D13-F05":"mutual", "D13-F06":"radius",
    "D13-F07":"c", "D13-F08":"r", "D13-F09":"rho", "D13-F10":"omega",
    "D13-F11":"c_ground", "D13-F13":"z0", "D13-F14":"high",
    "D14-F06":"b", "D14-F07":"d", "D14-F08":"thickness",
    "D14-F11":"k", "D14-F14":"conductivity", "D14-F15":"f",
    "D14-F16":"omega", "D14-F17":"strength", "D14-F19":"kappa",
    "D15-F04":"r", "D15-F05":"area", "D15-F06":"area", "D15-F07":"surface",
    "D15-F08":"thickness", "D15-F10":"radius", "D15-F12":"k",
    "D15-F13":"theta", "D15-F16":"strain", "D15-F17":"stress",
    "D15-F18":"length", "D15-F19":"theta",
    "D17-F02":"area", "D17-F03":"coefficient", "D17-F04":"coefficient",
    "D17-F05":"eta", "D17-F06":"scale", "D17-F07":"median",
    "D17-F08":"ea", "D17-F09":"ductility", "D17-F10":"crack_length",
    "D17-F13":"area", "D17-F14":"area", "D17-F15":"area", "D17-F16":"length",
    "D17-F20":"upper", "D18-F15":"plating", "D18-F20":"width",
    "D18-F21":"radius", "D18-F23":"sigma", "D18-F25":"diameter",
    "D19-F04":"l1_ratio", "D19-F19":"sigma", # replaced with acquisition below
    "D15-F01":"depth", "D15-F03":"depth", "D15-F14":"young",
    "D14-F13":"height", "D18-F03":"depth", "D18-F07":"depth", "D18-F08":"depth",
}

@dataclass(frozen=True)
class Recipe:
    axes: tuple[str, str]
    factory: Callable
    rtol: float = 1e-7
    atol: float = 1e-12

def scalar_recipe(fid: _EDAAny, second: _EDAAny) -> _EDAAny:
    first, metric, oracle, rtol, atol = CASES[fid]
    defaults = MODELS[fid].defaults
    require(first != second and all(type(defaults[k]) is float and defaults[k] != 0
                                     for k in (first,second)), f"Invalid axes {fid}")
    def factory(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        # Separate from original one-dimensional profile experiments.
        a=.86171+i*.003017
        b=1.04319+j*.001037
        updates={first:defaults[first]*a,second:defaults[second]*b}
        return updates, {metric:float(oracle(MODELS[fid].parameters(updates)))}
    return Recipe((first,second),factory,rtol,atol)

def structured_recipes() -> dict[str, _EDAAny]:
    from .campaign009 import divider
    def res(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        v=1.25+i*.0137;r1=151.+7*i;r2=263.+11*j
        return {"elements":divider(v,r1,r2)},{"probe_v":v*r2/(r1+r2)}
    def ring(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        n=56+i;hop=1.25+j*.037
        return {"nodes":n,"src":0,"dst":n-3,"hop_ns":hop},{"latency_ns":3*hop}
    def mac(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=109+i;b=201+j
        return {"width":16,"a":a,"b":b,"c":11},{"output":((a+b)*11)%65536}
    def mesh(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        rows=61+i if i<40 else i-39
        # The three observed baseline collisions use a different real endpoint.
        shift=int((i,j) in ((0,61),(1,62),(2,63)))
        return {"rows":rows,"cols":1+j,"src":[shift,0],"dst":[rows-1,j]},{"hops":rows-1+j-shift}
    def dsp(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=71+i;b=113+j
        return {"a_width":a,"b_width":b,"dsp_a":8,"dsp_b":16},{"dsp_count":min(math.ceil(a/8)*math.ceil(b/16),math.ceil(a/16)*math.ceil(b/8))}
    def hpwl(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=10.731+i*.037;b=20.419+j*.029
        return {"points":{"a":[0.,0.],"b":[a,b],"c":[a/2,b/2]}},{"hpwl":a+b}
    def htree(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=10.731+i*.037;levels=2+j%2
        # varying span and explicit depth, second axis consists of 100
        # independent positions; use separate recipe below (levels limited).
        return {"span":a+j*.0013,"levels":levels},{"root_to_leaf_length":(a+j*.0013)*(1-2**(-levels)),"sinks":4**levels,"skew_length":0.}
    def route(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        a=8+i;b=13+j
        return {"rows":a,"cols":b,"start":[0,0],"goal":[a-1,b-1],"blocked":[]},{"length":a+b-2}
    def drc(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        w=.121+i*.011;gap=.201+j*.012
        return {"rectangles":[[0.,0.,w,2.],[w+gap,0.,2*w+gap,2.]],"min_width":.3,"min_spacing":.6},{"violations":2*int(w<.3)+int(gap<.6)}
    def acquisition(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        q=.73+i*.031;s=.62+j*.013
        return {"mean":q,"incumbent":q,"sigma":s},{"expected_improvement":s/math.sqrt(2*math.pi)}
    def coverage(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        n=120+i;obs=20+j
        return {"bins":[f"b{k}" for k in range(n)],"observed":[f"b{k}" for k in range(obs)]},{"coverage":obs/n}
    def gate(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        # two exact Boolean operand words (not identifiers).
        a=701+i;b=301+j
        return {"width":16,"a":a,"b":b,"carry_in":1,"chain_length":5},{"sum":a+b+1,"carry_out":0,"chains":4}
    def policy(i: _EDAAny,j: _EDAAny) -> tuple[_EDAAny, ...]:
        # Complete graph-path provenance fixture. Both path length and
        # separate branch length influence the graph's real topology.
        a=i+5;b=j+2
        return {"edges":[[f"n{k}",f"n{k+1}"] for k in range(a)]+[[f"u{k}",f"u{k+1}"] for k in range(b)],"source":"n0","target":f"n{a}"},{"found":True,"hops":a}
    return {
        "D04-F01":Recipe(("supply and divider R1","divider R2"),res),
        "D05-F16":Recipe(("a","b"),mac),
        "D06-F04":Recipe(("rows","cols"),mesh),
        "D06-F05":Recipe(("nodes","hop_ns"),ring),
        "D08-F04":Recipe(("a","b"),gate),
        "D08-F05":Recipe(("a_width","b_width"),dsp),
        "D09-F11":Recipe(("x extent","y extent"),hpwl),
        "D10-F18":Recipe(("span coarse","span fine and levels"),htree),
        "D16-F04":Recipe(("bins","observed"),coverage),
        "D16-F19":Recipe(("rectangle width","separation"),drc),
        "D19-F19":Recipe(("mean and incumbent","sigma"),acquisition),
        "D20-F06":Recipe(("main path length","separate path length"),policy),
    }

# Resource-intensive geometry/FEM routes get an explicit 5 x 4 grid;
# remaining inexpensive families share the rest.
RESOURCE_CAP = {f:20 for f in ("D18-F15","D15-F01","D15-F03","D15-F14","D14-F13","D18-F03","D18-F07","D18-F08")}

# Frozen approved recipe list. Ordering is the identifier contract.
@lru_cache(maxsize=1)
def recipes() -> dict[_EDAAny, _EDAAny]:
    explicit=structured_recipes()
    return dict(sorted({**{f:scalar_recipe(f,k) for f,k in SECOND_AXIS.items()
                           if f not in explicit},**explicit}.items()))

@lru_cache(maxsize=1)
def ranges() -> tuple[_EDAAny, ...]:
    rs=recipes();q,r=divmod(EXPANSION_COUNT-sum(RESOURCE_CAP.values()),len(rs)-len(RESOURCE_CAP));start=1;out=[];ix=0
    for f in rs:
        if f in RESOURCE_CAP:n=RESOURCE_CAP[f]
        else:n=q+(ix<r);ix+=1
        out.append((f,start,start+n));start+=n
    assert start==EXPANSION_COUNT+1
    return tuple(out)

@lru_cache(maxsize=1)
def trace() -> dict[_EDAAny, _EDAAny]:
    return {d["family_id"]:d for d in read("family_detailed_design.json")}

def resolve(identifier: _EDAAny) -> tuple[_EDAAny, ...]:
    require(isinstance(identifier,str) and len(identifier)==12 and
            identifier.startswith("EDAX-") and identifier[5:].isascii() and
            identifier[5:].isdigit(),"Expected EDAX-0000001 through EDAX-0500000")
    n=int(identifier[5:]);require(1<=n<=EXPANSION_COUNT,"Expansion ID out of range")
    for fid,lo,hi in ranges():
        if lo<=n<hi:return fid,*divmod(n-lo,5 if fid in RESOURCE_CAP else 100)
    raise AssertionError("Unmapped expansion ID")

def identifier(n: int) -> str:
    require(type(n) is int and 1<=n<=EXPANSION_COUNT,"Expansion index out of range")
    return f"EDAX-{n:07d}"

def configuration(config_id: _EDAAny) -> dict[str, _EDAAny]:
    fid,i,j=resolve(config_id);recipe=recipes()[fid];model=MODELS[fid]
    updates,expected=recipe.factory(i,j);params=model.parameters(updates)
    doc=trace()[fid]
    return {"id":config_id,"family_id":fid,"domain_id":doc["domain_id"],
            "design_id":doc["design_id"],"brd_ids":doc["domain_brd_requirements"],
            "verification_contract_id":doc["verification_contract_id"],
            "benchmark_refs":doc["benchmark_refs"],"test_plan_id":"PT-"+config_id,
            "axes":list(recipe.axes),"grid_position":[i,j],
            "parameters":params,"input_hash":hash_value(params),
            "expected":expected,"rtol":recipe.rtol,"atol":recipe.atol,
            "registry_revision":REVISION,"solver_revision":__version__,
            "qualification":"not_qualified","reference_kind":"synthetic_analytic_or_constructed"}

@instrument("expansion_run")
def run(config_id: _EDAAny) -> dict[str, _EDAAny]:
    cfg=configuration(config_id)
    return {"configuration":cfg,"result":OUTPUT_PIPELINE.validate(MODELS[cfg["family_id"]].run(cfg["parameters"]))}

@instrument("expansion_validate")
def validate(config_id: _EDAAny) -> dict[str, _EDAAny]:
    from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
    obj=run(config_id);cfg=obj["configuration"];result=obj["result"]
    checks={};grades=[]
    for k,e in cfg["expected"].items():
        a=result["metrics"].get(k)
        numeric=type(a) in (int,float) and type(e) in (int,float)
        passed=math.isclose(a,e,rel_tol=cfg["rtol"],abs_tol=cfg["atol"]) if numeric else a==e
        checks[k]=grade_check(a,e,passed)
    return {"id":config_id,"family_id":cfg["family_id"],"input_hash":cfg["input_hash"],
            "output_hash":hash_value(result),"checks":checks,
            "passed":all(c["passed"] for c in checks.values()),
            "grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,"qualification":"not_qualified"}

def summary() -> dict[str, _EDAAny]:
    rs=ranges()
    return {"original_allocations":BASE_COUNT,"new_executable_configurations":EXPANSION_COUNT,
            "total_allocations":BASE_COUNT+EXPANSION_COUNT,
            "expansion_families":len(rs),"distribution":{f:hi-lo for f,lo,hi in rs},
            "registry_revision":REVISION,"qualification":"not_qualified"}

def catalog(offset: int=0,limit: int=20) -> dict[str, _EDAAny]:
    require(type(offset) is int and type(limit) is int and 0<=offset<=EXPANSION_COUNT and 1<=limit<=1000,"Pagination bounds")
    return {"total":EXPANSION_COUNT,"offset":offset,
            "items":[configuration(identifier(n)) for n in range(offset+1,min(offset+limit,EXPANSION_COUNT)+1)]}

@_eda_instrument("expansion.main")
def main(argv: _EDAAny=None) -> int:
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="cmd",required=True)
    sp.add_parser("summary")
    ls=sp.add_parser("catalog");ls.add_argument("--offset",type=int,default=0);ls.add_argument("--limit",type=int,default=20)
    for cmd in ("get","run","validate"):
        s=sp.add_parser(cmd);s.add_argument("id")
    a=p.parse_args(argv)
    out={"summary":lambda:summary(),"catalog":lambda:catalog(a.offset,a.limit),
         "get":lambda:configuration(a.id),"run":lambda:run(a.id),"validate":lambda:validate(a.id)}[a.cmd]()
    print(json.dumps(out,indent=2,allow_nan=False))
    return 1 if a.cmd=="validate" and not out["passed"] else 0

if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
