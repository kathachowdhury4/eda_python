"""Complete allocation contracts and safe 3D scaffolding.

Contract validation establishes structural consistency, never physical correctness.
All allocation IDs have a route; unimplemented and unbound routes fail closed.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
from functools import lru_cache
from collections import Counter
import hashlib,json,math,pathlib
from .catalog import DATA,read,hash_value
from .models import MODELS
from .spec import require,finite_tree,UnsupportedError,clean
from . import __version__

@lru_cache(maxsize=1)
def baseline() -> 'tuple[_EDAAny, ...]':
    f=read("family_detailed_design.json");p=read("profile_definitions.json")
    return ({x["family_id"]:x for x in f},{x["id"]:x for x in p},{x["brd_id"] for x in read("brd_requirement_design_trace.json")},{x["id"] for x in read("benchmark_design_trace.json")})

def validate_record(record: '_EDAAny') -> 'bool':
    f,p,req,bench=baseline()
    fid=record.get("family_id");pid=record.get("profile_id");slot=record.get("configuration_slot");aid=record.get("model_allocation_id")
    require(fid in f and pid in p and type(slot)is int and 1<=slot<=20,"Unknown family, profile or slot")
    require(isinstance(aid,str) and len(aid)==10 and aid.startswith("EDA-") and aid[4:].isdigit() and 1<=int(aid[4:])<=80000,"Invalid allocation ID")
    d=f[fid]
    for key in ("domain_id","family_name","solver_facade","route_label","design_id"):
        require(record.get(key)==d[key],f"Allocation {key} mismatch")
    require(record.get("family_verification_contract_id")==d["verification_contract_id"] and record.get("configuration_test_plan_id")=="PT-"+aid,"Verification contract mismatch")
    require(record.get("profile_name")==p[pid]["name"] and record.get("profile_definition")==p[pid]["description"],"Profile mismatch")
    require(record.get("domain_requirement_ids")==d["domain_brd_requirements"] and set(record["domain_requirement_ids"])<=req,"Requirement trace mismatch")
    require(record.get("benchmark_refs")==d["benchmark_refs"] and set(record["benchmark_refs"])<=bench,"Benchmark trace mismatch")
    require(all(record.get(k) is None for k in ("parameter_values","source_reference","implementation_revision","validation_evidence","config_test_evidence")),"Original baseline must remain immutable")
    return True

def contract(record: '_EDAAny') -> 'dict[str, _EDAAny]':
    validate_record(record)
    f,p,_,_=baseline();d=f[record["family_id"]];fid=d["family_id"];m=MODELS.get(fid)
    nominal=record["profile_id"]=="P01" and record["configuration_slot"]==1
    runtime=record.get("runtime",{})
    status="bounded_reference_implemented" if m else "solver_adapter_stub"
    if m and nominal:route="reference_fixture"
    elif m and runtime.get("status")=="bound_exploratory":route="bound_exploratory"
    elif m:route="unbound_configuration"
    else:route="blocked_missing_solver"
    return {"allocation_id":record["model_allocation_id"],"family_id":fid,"design_id":d["design_id"],"solver_route":d["route_label"],"profile_id":record["profile_id"],"slot":record["configuration_slot"],"test_plan":record["configuration_test_plan_id"],"family_verification_contract":d["verification_contract"],"family_verification_contract_id":d["verification_contract_id"],"brd_ids":d["domain_brd_requirements"],"benchmark_refs":d["benchmark_refs"],"planned_algorithm":d["algorithm_design"],"implementation_status":status,"route_status":route,"contract_validation":"passed","parameter_defaults":m.defaults if m else None,"scope":m.scope if m else None,"required_inputs":d["source_family"]["inputs"],"outputs_contract":d["source_family"]["outputs"],"qualification":"not_qualified","scientific_validation":"not_established_by_contract","revision":__version__,"geometry_interface":"3d_preview_stub"}

def geometry_stub(request: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Validate mesh envelope then prepare a box preview. No solver or fields."""
    finite_tree(request)
    require(isinstance(request,dict) and set(request)=={"dimensions_m","origin_m","cells","physics","boundary_conditions"},"3D request fields")
    dims=request["dimensions_m"];origin=request["origin_m"];cells=request["cells"]
    require(isinstance(dims,list) and isinstance(origin,list) and isinstance(cells,list) and len(dims)==len(origin)==len(cells)==3,"3D axis count")
    require(all(type(x) in (float,int) and 1e-12<=x<=10 for x in dims) and all(type(x) in (float,int) and abs(x)<=10 for x in origin),"Geometry SI bounds")
    require(all(type(x)is int and 1<=x<=256 for x in cells) and math.prod(cells)<=1_000_000,"Mesh cell budget")
    require(request["physics"] in ("electrostatic","electromagnetic","thermal","mechanical","fluid","transport","geometry"),"Unsupported physics")
    bc=request["boundary_conditions"]
    require(isinstance(bc,list) and len(bc)<=6,"Boundary condition list")
    names=set()
    types={"electrostatic":{"potential":"V","normal_flux":"C/m2"},"electromagnetic":{"pec":"1","pmc":"1","impedance":"ohm"},"thermal":{"temperature":"K","heat_flux":"W/m2","insulated":"1"},"mechanical":{"displacement":"m","traction":"Pa","fixed":"1"},"fluid":{"pressure":"Pa","velocity":"m/s","no_slip":"1"},"transport":{"density":"1/m3","particle_flux":"1/m2/s"},"geometry":{}}
    for row in bc:
        require(isinstance(row,dict) and set(row)=={"face","type","value","unit"},"Boundary condition fields")
        require(row["face"] in ("xmin","xmax","ymin","ymax","zmin","zmax") and row["face"] not in names,"Duplicate or unknown face");names.add(row["face"])
        require(row["type"] in types[request["physics"]] and row["unit"]==types[request["physics"]][row["type"]],"Physics/unit mismatch")
        kind=row["type"];v=row["value"]
        if kind in ("displacement","traction","velocity"):require(isinstance(v,list) and len(v)==3 and all(type(x) in (float,int) for x in v),"Vector condition")
        else:require(type(v) in (float,int),"Scalar condition")
        if kind in ("pec","pmc","insulated","fixed","no_slip"):require(v==0,"Homogeneous boundary value must be zero")
        if kind=="temperature":require(v>0,"Temperature must be positive kelvin")
        if kind=="density":require(v>=0,"Density must be nonnegative")
    x,y,z=origin;a,b,c=dims
    vertices=[[x+i*a,y+j*b,z+k*c] for i,j,k in ((0,0,0),(1,0,0),(1,1,0),(0,1,0),(0,0,1),(1,0,1),(1,1,1),(0,1,1))]
    triangles=[[0,2,1],[0,3,2],[4,5,6],[4,6,7],[0,1,5],[0,5,4],[1,2,6],[1,6,5],[2,3,7],[2,7,6],[3,0,4],[3,4,7]]
    return {"status":"geometry_preview_only","scientific_result":None,"field":None,"qualification":"not_qualified","geometry":{"vertices_m":vertices,"surface_triangles":triangles,"preview_only":True},"request_hash":hash_value(request),"mesh_plan":{"requested_cells":cells,"cell_count":math.prod(cells),"generated_volume_mesh":False,"dimensions_m":dims},"physics":request["physics"],"boundary_conditions":bc,"message":"Box envelope only. No volume meshing, PDE assembly, numerical solution or field validation performed."}

DEFAULT_3D={"dimensions_m":[.001,.001,.0001],"origin_m":[0.,0.,0.],"cells":[4,4,2],"physics":"geometry","boundary_conditions":[]}

@_eda_instrument("contracts.dispatch")
def dispatch(service: '_EDAAny',id: '_EDAAny',parameters: '_EDAAny'=None,preview: '_EDAAny'=None) -> 'dict[str, _EDAAny]':
    r=service.catalog.get(id);c=contract(r)
    if preview is not None:
        return {"allocation_contract":c,"status":"geometry_preview_only","preview":geometry_stub(preview),"solver_run":None}
    if c["route_status"] not in ("reference_fixture","bound_exploratory"):
        if parameters is not None: require(False,"Bind distinct admissible parameters before executing an unbound allocation")
        return {"allocation_contract":c,"status":c["route_status"],"solver_run":None,"scientific_result":None,"qualification":"not_qualified"}
    out=service.run(id,parameters)
    return {"allocation_contract":c,"status":out["status"],"solver_run":out}
def validate_all(destination: '_EDAAny') -> 'dict[str, _EDAAny]':
    """Read immutable source sequentially, check every allocation and exact coverage."""
    dest=pathlib.Path(destination);dest.parent.mkdir(parents=True,exist_ok=True)
    ids=set();keys=set();counts=Counter();h=hashlib.sha256()
    f,p,_,_=baseline()
    with (DATA/"model_configuration_design_trace.jsonl").open("rb") as source,dest.open("w",encoding="utf8") as output:
        for line in source:
            h.update(line);r=json.loads(line);c=contract(r)
            aid=c["allocation_id"];key=(c["family_id"],c["profile_id"],c["slot"])
            require(aid not in ids and key not in keys,"Duplicate allocation identity");ids.add(aid);keys.add(key);counts[c["route_status"]]+=1
            # Per-allocation evidence explicitly separates contract/dispatch coverage from simulation.
            row={"allocation_id":aid,"family_id":key[0],"profile_id":key[1],"slot":key[2],"design_id":c["design_id"],"test_plan":c["test_plan"],"route":c["solver_route"],"route_status":c["route_status"],"input_record_sha256":hashlib.sha256(line).hexdigest(),"contract_validation":"passed","scientific_validation":"not_executed_by_contract_test","qualification":"not_qualified","geometry_stub_available":True}
            output.write(json.dumps(row,separators=(",",":"))+"\n")
    require(ids=={f"EDA-{i:06d}" for i in range(1,80001)},"Allocation ID gaps")
    require(keys=={(fid,pid,s) for fid in f for pid in p for s in range(1,21)},"Family/profile/slot gaps")
    require(h.hexdigest()==read("manifest.json")["files"]["model_configuration_design_trace.jsonl"],"Source integrity mismatch")
    return {"allocation_contract_checks":len(ids),"allocation_contract_passed":len(ids),"families_routed":len(f),"profile_count":len(p),"slots_per_profile":20,"route_counts":dict(counts),"geometry_stub_contracts":len(ids),"scientific_validation_override":False,"baseline_sha256":h.hexdigest(),"evidence_sha256":hashlib.sha256(dest.read_bytes()).hexdigest(),"note":"80,000 structural checks, not 80,000 numerical or physical validations."}
