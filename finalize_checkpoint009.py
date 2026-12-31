"""Record only measured checkpoint-009 results and preserve allocation lineage."""
import collections,csv,datetime,json,pathlib,re
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/"reports"
def read(name):return json.loads((R/name).read_text())
summary=read("model_modules_009_summary.json")
assert summary["contract_pass"]==80000 and summary.get("numerical_fail",0)==0
numerical=summary["numerical_pass"];custom=summary["custom_input_execution_available"];blocked=summary["blocked_missing_solver"];unbound=summary["unbound_configuration"]
assert numerical+unbound+blocked==80000 and custom==80000-blocked
previous={};old=read("model_modules_008_summary.json")["numerical_pass"]
for line in (R/"model_modules_008_evidence.jsonl").open():
 row=json.loads(line)
 if row["passed"] is True:previous[row["allocation_id"]]=row["input_hash"]
assert len(previous)==old
counts=collections.Counter();by_domain=collections.Counter();groups=collections.Counter();preserved=0
with (ROOT/"data/model_configuration_design_trace.jsonl").open() as a,(R/"model_modules_009_evidence.jsonl").open() as b:
 for l,m in zip(a,b):
  design,e=json.loads(l),json.loads(m);aid=design["model_allocation_id"];assert aid==e["allocation_id"]
  counts[e["status"]]+=1
  if aid in previous:
   assert e["passed"] is True and e["input_hash"]==previous[aid],f"Regression in previous allocation {aid}"
   preserved+=1
  if e["passed"] is True:by_domain[design["domain_id"]]+=1
  elif e["status"] in ("unbound_configuration","blocked_missing_solver"):
   groups[(design["family_id"],design["family_name"],design["profile_id"],e["status"])]+=1
assert sum(counts.values())==80000 and preserved==old and sum(groups.values())==80000-numerical
with (R/"checkpoint009_open_allocations_by_family_profile.csv").open("w") as f:
 w=csv.writer(f);w.writerow(["family_id","family_name","profile_id","status","allocation_count","next_step"])
 for (fid,name,p,status),n in sorted(groups.items()):
  w.writerow([fid,name,p,status,n,"Exact versioned compact-model implementation and independent reference deck" if status=="blocked_missing_solver" else "Specify admissible profile-specific configuration and independent oracle; custom-input execution available"])
from eda.campaign import CASES,STRUCTURED,RANGES
family_custom=read("custom_execution009_family_summary.json");assert family_custom["execution_passed"]==382 and family_custom["blocked_as_expected"]==18
testlog=(R/"test_checkpoint009_log.txt").read_text()
tests=int(re.search(r"Ran (\d+) tests",testlog).group(1))
assert testlog.rstrip().endswith("OK"),"Full regression suite must pass"
install_log=(R/"campaign009_install_log.txt").read_text()
matches=re.findall(r'\{\s*"checked":\s*(\d+),\s*"inserted":\s*(\d+),\s*"already_bound":\s*(\d+),\s*"qualification":\s*"not_qualified"\s*\}',install_log)
assert matches
checked,inserted,existing=map(int,matches[-1]);assert checked==numerical-summary["nominal_reference"] and inserted+existing==checked
catalog=read("campaign009_catalog_summary.json");assert catalog["bound_exploratory"]==checked and catalog["allocations"]==80000
state=read("status.json")
state.update(checkpoint=9,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),parameter_campaign_validated=checked,parameter_campaign_families=len(set(CASES)|{f for f,p in STRUCTURED}),parameter_campaign_profiles=sorted(set(RANGES)|{p for f,p in STRUCTURED}),executable_configurations_if_campaign_installed=numerical,remaining_unprepared_allocations=80000-numerical,unittest_total=tests,unittest_passed=tests,unittest_failed=0,model_source_numerical_checks_passed=numerical,module_source_blocked=blocked,module_source_unbound=unbound,unbound_allocations_after_campaign=80000-numerical,standard_regression_tests_passed=tests,total_distinct_regression_and_targeted_tests_passed=tests,custom_input_execution_available=custom,custom_family_execution_checks_passed=382,custom_exact_families_blocked_as_expected=18,prior_numerical_input_bindings_preserved=preserved,campaign_installation_verified=True,campaign_installation_checked=checked,technical_focus="model-first: source contracts, explicit custom inputs, and scoped numerical reference validation")
(R/"status.json").write_text(json.dumps(state,indent=2)+"\n")
trace={"checkpoint":9,"basis":"Original BRD 340 requirement IDs, 400 families and 80,000 allocation design/test-plan IDs preserved. Scope is model coding and scoped numerical acceptance, not full BRD closeout.","model_validation":{**summary,"previous_numerical_bindings_preserved":preserved,"validated_by_domain":dict(sorted(by_domain.items()))},"source":["eda/campaign009.py","eda/campaign009_extra.py","eda/campaign.py","eda/module_runtime.py","generate_model_modules.py"],"allocation_evidence":"reports/model_modules_009_evidence.jsonl","design_trace":"data/model_configuration_design_trace.jsonl","open_allocations":"reports/checkpoint009_open_allocations_by_family_profile.csv","full_brd_acceptance":False}
(R/"checkpoint009_brd_trace.json").write_text(json.dumps(trace,indent=2)+"\n")
doc=f"""# Python EDA model-first development checkpoint 009
**29 December 2026**

## Verified delivery
| Metric | Result |
|---|---:|
| Individual Python configuration source files | 80,000 |
| Source contracts passing | 80,000 |
| Allocations with explicit custom-input execution available | {custom:,} |
| Implemented family kernels with custom-input execution smoke tests | 382 |
| Exact compact families failing closed as intended | 18 |
| Distinct prepared, numerically passing configurations | {numerical:,} |
| Previously validated bindings preserved | {preserved:,} |
| Newly validated configurations versus checkpoint 008 | {numerical-old:,} |
| Remaining unbound configurations (custom execution available) | {unbound:,} |
| Blocked exact compact-model allocations | {blocked:,} |
| Non-nominal campaign bindings installed and verified | {checked:,} |
| Python regression tests passed | {tests:,} |
| Manufacturing-qualified models | 0 |

## Scope
New synthetic verification cases cover circuit operating conditions, RC and diode equations, structured discrete logic, FPGA, NoC, graph-placement/routing, timing and power, stochastic transport, EM and thermal reference scenarios, geometry, verification, bounded optimization, ML and access-controlled orchestration. P07 uses reproducible stratified synthetic perturbations; it is not a process-corner distribution. Profiles and test-plan IDs remain in the BRD trace. Every passed source was compiled and tested by the generation run, and every admitted numerical input was checked for unique parameters within the family. Neither nominal nor custom execution implies foundry-grade qualification.

**The 80,000 source files are shared-family configuration modules, not 80,000 distinct physical equations.** {numerical:,} have prepared synthetic reference configurations; {unbound:,} can execute complete client-provided family parameters but still lack a validated allocation-specific configuration. The remaining {blocked:,} files correctly fail closed pending the exact component models and reference decks. No simulated success is returned for those families.

## Reproduce
Unzip both matching archives under one parent so the eda_python directories merge. In eda_python, install dependencies from requirements.txt, then run:
```sh
python -m unittest discover -s tests -v
python -m eda --db /tmp/eda.db install-reference-campaign
python -m eda --db /tmp/eda.db summary
python verify_campaign009.py
python verify_custom_models009.py
```

## Explicit module inputs
```python
from model_files import eda_000002 as model
template = model.input_template()
p = template["example_parameters"] # copy, then specify your complete inputs
result = model.solve_custom(p)
comparison = model.validate_custom(p, {{"midpoint_v": 0.625}}, "user-provided test reference")
```
Custom execution returns separate result/input/output hashes and scope, without altering any immutable allocation profile. Custom comparisons are caller-supplied evidence, not independent verification. The default solve() still fails closed for an unbound configuration.

## Evidence
- model_modules_009_evidence.jsonl — per-allocation results and hashes.
- model_modules_009_summary.json — actual archive total.
- campaign009_catalog_summary.json — database installation.
- custom_execution009_family_evidence.jsonl — all 400 family entry points.
- test_checkpoint009_log.txt — regression suite.
- checkpoint009_brd_trace.json — original design and test plan linkage.
- checkpoint009_open_allocations_by_family_profile.csv — remaining grouped coverage.
"""
(ROOT.parent/"outputs/EDA_Model_First_Verification_Report_009.md").write_text(doc)
(R/"checkpoint009_verification_report.md").write_text(doc)
print(json.dumps({"numerical":numerical,"new":numerical-old,"unbound":unbound,"blocked":blocked,"custom":custom,"tests":tests,"installed":checked,"old_preserved":preserved},indent=2))
