"""Generate traceability overlays. Original baseline data is never rewritten."""
import csv,hashlib,json,pathlib,inspect,datetime,collections
from eda.models import MODELS,ALTERNATE_MODELS
from eda.catalog import DATA,read,hash_value
from eda import __version__
ROOT=pathlib.Path(__file__).parent
R=ROOT/"reports";R.mkdir(exist_ok=True)
def write(name,obj):(R/name).write_text(json.dumps(obj,indent=2,ensure_ascii=False,allow_nan=False)+"\n")
def main():
    families=read("family_detailed_design.json");requirements=read("brd_requirement_design_trace.json")
    nominal={};allocated=0
    with (DATA/"model_configuration_design_trace.jsonl").open() as f,(R/"allocation_runtime_trace.csv").open("w",newline="") as c:
        w=csv.writer(c);w.writerow(["allocation_id","family_id","domain_id","profile","slot","design_id","test_plan","runtime_status","qualification"])
        for line in f:
            d=json.loads(line);allocated+=1;fid=d["family_id"]
            runnable=fid in MODELS and d["profile_id"]=="P01" and d["configuration_slot"]==1
            if runnable:nominal[fid]=d["model_allocation_id"]
            w.writerow([d["model_allocation_id"],fid,d["domain_id"],d["profile_id"],d["configuration_slot"],d["design_id"],d["configuration_test_plan_id"],"reference_fixture" if runnable else "allocated_unbound","not_qualified"])
    ref={};trace=[];passed=0
    for f in families:
        fid=f["family_id"];m=MODELS.get(fid);item={**f,"implementation":{"status":"allocated_unimplemented","code":None,"reference_fixture_id":None,"qualification":"none","design_acceptance":"not_tested"}}
        if m:
            try:check=m.check()
            except Exception as e:check={"passed":False,"error":str(e)}
            ref[fid]=check;passed+=int(check["passed"])
            path=pathlib.Path(inspect.getsourcefile(m.solver)).resolve().relative_to(ROOT.resolve()).as_posix()
            item["implementation"]={"status":"bounded_reference_implemented","scope":m.scope,"units":m.unit,"code":f"{path}:{m.solver.__name__}","source_sha256":hashlib.sha256((ROOT/path).read_bytes()).hexdigest(),"reference_fixture_id":nominal[fid],"fixture_parameters":m.defaults,"reference_check":check,"reference_test":"tests/test_eda.py::FamilyReferenceTests.test_"+fid.replace("-","_"),"qualified":False,"design_acceptance":"full original verification contract not demonstrated"}
        trace.append(item)
    write("family_implementation_trace.json",trace);write("reference_checks.json",ref)
    alternatives=[]
    for fid,m in sorted(ALTERNATE_MODELS.items()):
        check=m.check();path=pathlib.Path(inspect.getsourcefile(m.solver)).resolve().relative_to(ROOT.resolve()).as_posix()
        alternatives.append({"family_id":fid,"scope":m.scope,"code":f"{path}:{m.solver.__name__}","reference_check":check,"status":"alternative formulation retained; not an extra family or bound allocation"})
    write("alternate_formulations.json",alternatives)
    with (R/"family_implementation_trace.csv").open("w",newline="") as c:
        w=csv.writer(c);w.writerow(["family_id","family_name","route","design_id","status","code","nominal_fixture","reference_pass","qualification"])
        for r in trace:
            i=r["implementation"];w.writerow([r["family_id"],r["family_name"],r["route_label"],r["design_id"],i["status"],i.get("code"),i.get("reference_fixture_id"),i.get("reference_check",{}).get("passed"),"not_qualified"])
    brd=[]
    for r in requirements:
        matches=[f for f in trace if r["domain_id"]==f["domain_id"] and f["implementation"]["status"]=="bounded_reference_implemented"]
        brd.append({**r,"implementation_overlay":{"related_reference_families":[f["family_id"] for f in matches],"relation":"same domain; does not establish acceptance coverage","original_acceptance_status":"not_executed_in_full","full_brd_acceptance_passed":False}})
    write("brd_implementation_trace.json",brd)
    with (R/"brd_implementation_trace.csv").open("w",newline="") as c:
        w=csv.writer(c);w.writerow(["brd_id","requirement","owner","proposed_test","acceptance","related_reference_families","full_acceptance"])
        for r in brd:w.writerow([r["brd_id"],r["brd_requirement"],r["design_owner"],r["proposed_test_id"],r["acceptance_contract"],";".join(r["implementation_overlay"]["related_reference_families"]),"not_executed_in_full"])
    stats={"version":__version__,"created_utc":datetime.datetime.now(datetime.timezone.utc).isoformat(),"allocation_ids":allocated,"candidate_families":len(families),"implemented_reference_families":len(MODELS),"nominal_fixtures":len(nominal),"reference_checks_passed":passed,"reference_checks_failed":len(MODELS)-passed,"alternative_formulations":len(alternatives),"alternative_reference_checks_passed":sum(int(x["reference_check"]["passed"]) for x in alternatives),"unbound_allocations":allocated-len(nominal),"unimplemented_families":len(families)-len(MODELS),"qualified_models":0,"brd_ids_mapped":len(brd),"full_brd_acceptance_passed":0,"scope_by_domain":dict(sorted(collections.Counter(k[:3] for k in MODELS).items())),"note":"Reference checks are hand-designed analytic/sanity fixtures. They are not independent third-party validation, foundry signoff or complete BRD acceptance."}
    write("status.json",stats);print(json.dumps(stats))
    assert allocated==80000 and len(families)==400 and len(brd)==340 and len(nominal)==len(MODELS) and passed==len(MODELS) and all(x["reference_check"]["passed"] for x in alternatives)
if __name__=="__main__":main()
