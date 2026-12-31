"""Family-balanced registry: 400 families x 10,000 allocation slots.

One stable source module per family, with the original 200 BRD allocations
unchanged. New slots represent actual research configurations only when a
recipe exists and the parameters are unique; other slots fail closed.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from eda.architecture import run_cli as _eda_run_cli
from functools import lru_cache
import math
from .reference_quality import grade_check,grade_checks,MIN_REFERENCE_GRADE
from .catalog import DATA,hash_value
from .models import MODELS
from .spec import require, UnsupportedError
from .expansion import recipes as pilot_recipes
from .family_grid_recipes import recipes as more_recipes
from .family_grid_recipes2 import recipes as third_recipes
from .family_grid_recipes3 import recipes as fourth_recipes
from .family_grid_recipes4 import recipes as fifth_recipes
from .family_grid_extended import STRATEGIES as EXTENDED_STRATEGIES, recipes as sixth_recipes
from .expansion import trace, RESOURCE_CAP
from .module_runtime import expected_binding,validate_module
from .observability import instrument
from .patterns import OUTPUT_PIPELINE
from . import __version__
import json

SLOTS=10_000
ORIGINAL_SLOTS=200
EXTENSION_SLOTS=9_800
GRID_REVISION="family-grid-v1"

@lru_cache(maxsize=1)
def all_families() -> 'tuple[_EDAAny, ...]':
    return tuple(trace())

@lru_cache(maxsize=1)
def recipe_index() -> 'dict[_EDAAny, _EDAAny]':
    return {**pilot_recipes(),**more_recipes(),**third_recipes(),**fourth_recipes(),**fifth_recipes(),**sixth_recipes()}

@lru_cache(maxsize=1)
def originals() -> 'tuple[_EDAAny, ...]':
    # Lazily indexed, exact original, immutable BRD records.
    with (DATA/"model_configuration_design_trace.jsonl").open() as f:
        data=[json.loads(l) for l in f]
    assert len(data)==80_000
    return tuple(data)

def allocation_id(fid: '_EDAAny',slot: 'int') -> 'str':
    require(fid in trace() and type(slot) is int and 1<=slot<=SLOTS,"Invalid family or slot")
    if slot<=ORIGINAL_SLOTS:
        return f"EDA-{all_families().index(fid)*ORIGINAL_SLOTS+slot:06d}"
    return f"EDA4-{fid}-{slot:05d}"

def parse(aid: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    require(isinstance(aid,str),"Invalid allocation ID")
    if aid.startswith("EDA-") and len(aid)==10 and aid[4:].isdigit():
        n=int(aid[4:]);require(1<=n<=80_000,"Invalid original ID")
        idx,s=divmod(n-1,200);return all_families()[idx],s+1
    require(aid.startswith("EDA4-") and len(aid)==18 and aid[12]=="-" and aid[13:].isascii() and aid[13:].isdigit(),"Invalid expanded allocation")
    fid=aid[5:12];slot=int(aid[13:])
    require(fid in trace() and 201<=slot<=SLOTS,"Invalid extension ID")
    return fid,slot

def metadata(fid: '_EDAAny',slot: '_EDAAny') -> 'dict[str, _EDAAny]':
    aid=allocation_id(fid,slot);d=trace()[fid]
    return {"id":aid,"family_id":fid,"slot":slot,"domain_id":d["domain_id"],
            "design_id":d["design_id"],"brd_ids":d["domain_brd_requirements"],
            "verification_contract_id":d["verification_contract_id"],
            "benchmark_refs":d["benchmark_refs"],"test_plan_id":"PT-"+aid,
            "registry_revision":GRID_REVISION,"solver_revision":__version__,
            "qualification":"not_qualified"}

FINITE_FAMILIES=set()

def strategy(fid: '_EDAAny',slot: '_EDAAny') -> '_EDAAny':
    return EXTENDED_STRATEGIES[fid] if slot>ORIGINAL_SLOTS and fid in EXTENDED_STRATEGIES else MODELS.get(fid)

def parameter_template(fid: '_EDAAny',slot: 'int'=1) -> '_EDAAny':
    allocation_id(fid,slot)
    engine=strategy(fid,slot)
    return engine.parameters() if engine is not None else None

@lru_cache(maxsize=1)
def repairs() -> '_EDAAny':
    path=DATA/"family_grid_duplicate_repairs.json"
    return json.loads(path.read_text()) if path.exists() else {}

def configuration(fid: '_EDAAny',slot: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    out=metadata(fid,slot)
    if slot<=200:
        record=originals()[all_families().index(fid)*200+slot-1]
        assert record["model_allocation_id"]==out["id"]
        status,p,e=expected_binding(record)
        return dict(out,status=status,parameters=p,expected=e,
                    input_hash=hash_value(p) if p is not None else None,baseline_record=record)
    if fid not in MODELS:return dict(out,status="blocked_missing_exact_solver",parameters=None,expected=None)
    if fid in FINITE_FAMILIES:return dict(out,status="finite_semantic_space_requires_new_contract",parameters=None,expected=None)
    recipe=recipe_index().get(fid)
    if recipe is None:return dict(out,status="unbound_pending_admissible_recipe",parameters=None,expected=None)
    i,j=divmod(slot-201,100)
    p,e=recipe.factory(i,j);p=strategy(fid,slot).parameters(p)
    if out["id"] in repairs():
        repair=repairs()[out["id"]]
        require(hash_value(p)==repair["previous_duplicate_hash"],"Repair input drift")
        p=strategy(fid,slot).parameters(repair["parameters"]);e=repair["expected"]
        require(hash_value(p)==repair["input_hash"],"Repair hash drift")
    return dict(out,status="executable_synthetic_reference",parameters=p,expected=e,
                axes=recipe.axes,grid_position=[i,j],input_hash=hash_value(p),
                strategy_revision="extended-v1" if fid in EXTENDED_STRATEGIES else "baseline-v1",
                rtol=recipe.rtol,atol=recipe.atol)

@instrument("family_grid_solve")
def solve(fid: '_EDAAny',slot: '_EDAAny',custom_parameters: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    cfg=configuration(fid,slot)
    if fid not in MODELS:raise UnsupportedError("Missing exact solver for "+fid)
    m=strategy(fid,slot)
    if custom_parameters is not None:
        require(isinstance(custom_parameters,dict) and set(custom_parameters)==set(m.defaults),"Supply all named parameters")
        p=m.parameters(custom_parameters)
        return {"configuration":cfg,"execution_kind":"custom_exploratory","result":OUTPUT_PIPELINE.validate(m.run(p))}
    if cfg["parameters"] is None:raise UnsupportedError(cfg["status"])
    return {"configuration":cfg,"execution_kind":"curated_reference","result":OUTPUT_PIPELINE.validate(m.run(cfg["parameters"]))}

@instrument("family_grid_validate")
def validate(fid: '_EDAAny',slot: '_EDAAny') -> '_EDAAny':
    cfg=configuration(fid,slot)
    if slot<=200:
        return validate_module(cfg["baseline_record"],cfg["status"],cfg["parameters"],cfg["expected"])
    if cfg["parameters"] is None:return {"id":cfg["id"],"family_id":fid,"status":cfg["status"],"passed":None,"qualification":"not_qualified"}
    result=OUTPUT_PIPELINE.validate(strategy(fid,slot).run(cfg["parameters"]))
    checks={};grades=[]
    for k,e in cfg["expected"].items():
        if k=="truth_signature" and fid=="D05-F04":
            import sympy as sp
            variables=sp.symbols("a b c d")
            expr=sp.sympify(result["metrics"]["expression"],locals=dict(zip("abcd",variables)))
            require(expr.free_symbols<=set(variables),"Unexpected Boolean variables")
            a=sum(1<<index for index in range(16) if bool(expr.subs({symbol:bool(index>>(3-n)&1) for n,symbol in enumerate(variables)})))
        else:a=result["metrics"].get(k)
        num=type(a) in (int,float) and type(e) in (int,float)
        ok=math.isclose(a,e,rel_tol=cfg["rtol"],abs_tol=cfg["atol"]) if num else a==e
        checks[k]=grade_check(a,e,ok)
    return {"id":cfg["id"],"family_id":fid,"input_hash":cfg["input_hash"],"output_hash":hash_value(result),"checks":checks,"grade":grade_checks(checks),"minimum_grade_required":MIN_REFERENCE_GRADE,
            "passed":all(x["passed"] for x in checks.values()),"qualification":"not_qualified"}

def compact_bundle(fid: '_EDAAny',bundle_path: '_EDAAny',approved_digest: '_EDAAny') -> '_EDAAny':
    """Explicit local approved equation data for otherwise blocked families."""
    from .compact_grid import CompactGridBundle
    from .compact_provider import BLOCKED_FAMILIES
    require(fid in BLOCKED_FAMILIES,"Compact bundle only valid for missing exact named model")
    bundle=CompactGridBundle.load(bundle_path,approved_digest)
    require(bundle.family_id==fid,"Compact bundle family mismatch")
    return bundle

def summary() -> 'dict[str, _EDAAny]':
    fam=all_families();r=recipe_index()
    return {"family_count":len(fam),"slots_per_family":SLOTS,"original_allocations":80_000,"new_allocation_slots":len(fam)*EXTENSION_SLOTS,
            "total_allocations":len(fam)*SLOTS,"implemented_families":len(MODELS),
            "recipe_families":len(r),"new_recipe_candidate_slots":len(r)*EXTENSION_SLOTS,
            "missing_exact_solver_families":len(fam)-len(MODELS),
            "finite_semantic_space_families":len(FINITE_FAMILIES),
            "additional_unbound_family_count":len(fam)-len(r)-(len(fam)-len(MODELS))-len(FINITE_FAMILIES),
            "qualification":"not_qualified","note":"Allocation count is not a count of completed numerical validations."}

def page(fid: '_EDAAny',offset: 'int'=0,limit: 'int'=20) -> 'dict[str, _EDAAny]':
    require(type(offset) is int and type(limit) is int and 0<=offset<=SLOTS and 1<=limit<=1000,"Pagination")
    return {"family_id":fid,"total":SLOTS,"offset":offset,
            "items":[configuration(fid,s) for s in range(offset+1,min(SLOTS,offset+limit)+1)]}

@_eda_instrument("family_grid.main")
def main(argv: '_EDAAny'=None) -> 'int':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    sp=p.add_subparsers(dest="cmd",required=True)
    sp.add_parser("summary")
    c=sp.add_parser("catalog");c.add_argument("family");c.add_argument("--offset",type=int,default=0);c.add_argument("--limit",type=int,default=20)
    for cmd in ("get","run","validate"):
        x=sp.add_parser(cmd);x.add_argument("id")
    a=p.parse_args(argv)
    if a.cmd=="summary":out=summary()
    elif a.cmd=="catalog":out=page(a.family,a.offset,a.limit)
    else:
        f,slot=parse(a.id)
        out={"get":configuration,"run":solve,"validate":validate}[a.cmd](f,slot)
    print(json.dumps(out,indent=2,allow_nan=False))
    return int(a.cmd=="validate" and out.get("passed") is not True)

if __name__=="__main__":
    raise SystemExit(_eda_run_cli(main))
