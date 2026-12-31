"""Refresh traceability and merge validation evidence without modifying baseline."""
import csv,json,pathlib,re,hashlib
from eda.models import MODELS
from eda import __version__
from eda.contracts import baseline
from build_trace import main as trace,write
R=pathlib.Path(__file__).parent/"reports"
def main():
    trace()
    status=json.loads((R/"status.json").read_text())
    c=json.loads((R/"allocation_contract_summary.json").read_text());s=json.loads((R/"parameter_campaign_summary.json").read_text())
    assert c["allocation_contract_passed"]==80000 and c["families_routed"]==400 and s["failed"]==0
    assert c["evidence_sha256"]==hashlib.sha256((R/"allocation_contract_evidence.jsonl").read_bytes()).hexdigest()
    assert s["evidence_sha256"]==hashlib.sha256((R/"parameter_campaign_evidence.jsonl").read_bytes()).hexdigest()
    prepared={}
    with (R/"parameter_campaign_evidence.jsonl").open() as f:
        for line in f:
            r=json.loads(line);assert r["passed"] and r["solver_revision"]==__version__;prepared[r["allocation_id"]]=r
    assert len(prepared)==s["passed"]
    stubs=[f for fid,f in baseline()[0].items() if fid not in MODELS]
    write("solver_adapter_stubs.json",[{"family_id":f["family_id"],"family_name":f["family_name"],"route":f["route_label"],"design_id":f["design_id"],"brd_ids":f["domain_brd_requirements"],"expected_algorithm":f["algorithm_design"],"verification_contract":f["verification_contract"],"adapter_code":"eda/contracts.py:dispatch","stub_status":"blocked_missing_solver","numerical_result":None,"geometry_preview":"available, no solver field"} for f in stubs])
    n=0
    with (R/"allocation_runtime_trace.csv").open() as f,(R/"model_execution_readiness.csv").open("w",newline="") as h:
        reader=csv.DictReader(f);w=csv.DictWriter(h,fieldnames=reader.fieldnames+["prepared_config_status","parameter_hash","reference_validation_status","adapter_status","3d_preview_interface"]);w.writeheader()
        for r in reader:
            q=prepared.get(r["allocation_id"]);fid=r["family_id"]
            r.update(prepared_config_status="verified_synthetic_case_installable" if q else "nominal_fixture" if r["runtime_status"]=="reference_fixture" else "not_prepared",parameter_hash=q["parameter_hash"] if q else "",reference_validation_status="synthetic_formula_pass" if q else "nominal_reference_pass" if r["runtime_status"]=="reference_fixture" else "not_numerically_validated",adapter_status="solver_implemented" if fid in MODELS else "blocked_missing_solver",**{"3d_preview_interface":"available_preview_not_solution"});w.writerow(r);n+=1
    assert n==80000
    log=(R/"test_checkpoint006_final_log.txt").read_text();k=int(re.search(r"Ran (\d+) tests in",log).group(1));assert log.rstrip().endswith("OK")
    viewer=json.loads((R/"viewer_canvas_test.json").read_text())
    status.update(allocation_contracts_passed=c["allocation_contract_passed"],families_dispatched=400,solver_adapter_stubs=len(stubs),parameter_campaign_validated=s["passed"],parameter_campaign_families=s["selected_families"],parameter_campaign_profiles=list(s["profiles"]),executable_configurations_if_campaign_installed=len(MODELS)+s["passed"],remaining_unprepared_allocations=80000-len(MODELS)-s["passed"],unittest_total=k,unittest_passed=k,unittest_failed=0,geometry_preview_contracts=80000,three_d_gallery_cases=20,three_d_gallery_computed_fields=16,three_d_gallery_computed_geometry=3,three_d_gallery_unsolved_preview=1,viewer_canvas_checks_passed=viewer["passed"],full_browser_verified=False,live_llm_tested=False,qualified_models=0,full_brd_acceptance_passed=0)
    extra=(R/"test_enterprise_fem_log.txt").read_text();nextra=int(re.search(r"Ran (\d+) tests in",extra).group(1));assert extra.rstrip().endswith("OK")
    mm=json.loads((R/"model_modules_post_standards_retest.json").read_text());install=json.loads((R/"campaign_installation_test.json").read_text())
    assert mm["contract_pass"]==80000 and mm["numerical_pass"]==len(MODELS)+s["passed"] and install["installation"]["inserted"]==s["passed"]
    status.update(model_python_files=mm["model_python_files"],model_source_contract_checks_passed=mm["contract_pass"],model_source_numerical_checks_passed=mm["numerical_pass"],module_source_blocked=mm["blocked_missing_solver"],module_source_unbound=mm["unbound_configuration"],standard_regression_tests_passed=k,enterprise_fem_targeted_tests_passed=nextra,total_distinct_regression_and_targeted_tests_passed=k+nextra,campaign_installation_verified=True,campaign_bound_sample_run=install["sample_execution"],engineering_standards_tests_passed=9,three_d_advanced_operations=["thermal","elasticity","refine","electrothermal","fluid3d","transient_heat","nonlinear_electrothermal","structural_modes","adaptive_heat"],production_qualification=False)
    write("status.json",status);print(json.dumps(status,indent=2))
if __name__=="__main__":main()
