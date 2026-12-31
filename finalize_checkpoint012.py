"""Final measured model-validation status. Distinguish unique physical profiles,
repeated numerical route executions, and blocked negative tests."""
import collections,csv,datetime,json,pathlib,re,hashlib
from eda.campaign import CASES,STRUCTURED,RANGES
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
def load(name):return json.loads((R/name).read_text())
summary=load('model_modules_012_summary.json')
grades=load('model_reference_accuracy012_summary.json')
custom=load('model_custom_numerical_execution012_summary.json')
n=summary['numerical_pass'];unbound=summary['unbound_configuration'];blocked=summary['blocked_missing_solver']
assert n+unbound+blocked==80000 and summary['contract_pass']==80000
assert summary['prior_numerical_preserved']==45645 and summary['new_numerical_pass']==n-45645
assert summary['negative_validation_passed']==80000-n
assert custom['checked']==unbound and custom.get('fail',0)==0 and custom['pass']==unbound
assert grades.get('below_minimum',0)==0 and grades['met']+grades['relative_grade_not_defined_reference_comparison_passed']==n
# Explicitly cross-check every module's numerical or failed-closed disposition,
# source digest and custom route numerical evidence with original source trace.
older={};domain=collections.Counter();groups=collections.Counter();custom_rows={}
for line in (R/'model_modules_010_evidence.jsonl').open():
 r=json.loads(line)
 if r['passed'] is True:older[r['allocation_id']]=r['input_hash']
for line in (R/'model_custom_numerical_execution012.jsonl').open():
 r=json.loads(line);assert r['passed'] is True and r['allocation_id'] not in custom_rows
 custom_rows[r['allocation_id']]=r['source_sha256']
count=0;seen=set()
with (ROOT/'data/model_configuration_design_trace.jsonl').open() as a,(R/'model_modules_012_evidence.jsonl').open() as b:
 for l,m in zip(a,b):
  d,e=json.loads(l),json.loads(m);aid=d['model_allocation_id'];assert aid==e['allocation_id'] and aid not in seen;seen.add(aid)
  if aid in older:
   assert older[aid]==e['input_hash'] and e['passed'] is True;count+=1
  if e['passed'] is True:domain[d['domain_id']]+=1
  else:
   groups[(d['family_id'],d['family_name'],d['profile_id'],e['status'])]+=1
   if e['status']=='unbound_configuration':assert custom_rows.pop(aid)==e['source_sha256']
assert len(seen)==80000 and count==45645 and not custom_rows
with (R/'checkpoint012_open_allocations_by_family_profile.csv').open('w') as f:
 w=csv.writer(f);w.writerow(['family_id','family_name','profile_id','status','allocation_count','next_step'])
 for (fid,name,p,s),num in sorted(groups.items()):
  w.writerow([fid,name,p,s,num,'Exact versioned Python compact device equations with independent external reference deck' if s=='blocked_missing_solver' else 'Admissible profile-specific parameter set and independent numerical expected reference; repeated nominal API execution passed'])
assert sum(groups.values())==80000-n
testlog=(R/'test_checkpoint012_log.txt').read_text()
assert testlog.rstrip().endswith('OK')
tests=int(re.search(r'Ran (\d+) tests',testlog).group(1))
catalog=load('campaign012_catalog_summary.json')
assert catalog['allocations']==80000 and catalog['bound_exploratory']==n-382
install_log=(R/'campaign012_install_log.txt').read_text()
match=re.findall(r'\{\s*"checked":\s*(\d+),\s*"inserted":\s*(\d+),\s*"already_bound":\s*(\d+),\s*"qualification":\s*"not_qualified"\s*\}',install_log)
assert match
checked,inserted,existing=map(int,match[-1]);assert checked==n-382 and inserted+existing==checked
state=load('status.json')
assert state['adaptive_stage_budget_default']==95
state.update(checkpoint=12,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    parameter_campaign_validated=checked,parameter_campaign_families=len(set(CASES)|{f for f,p in STRUCTURED}),
    parameter_campaign_profiles=sorted(set(RANGES)|{p for f,p in STRUCTURED}),
    executable_configurations_if_campaign_installed=n,remaining_unprepared_allocations=80000-n,
    model_source_numerical_checks_passed=n,module_source_unbound=unbound,module_source_blocked=blocked,
    unbound_allocations_after_campaign=80000-n,unittest_total=tests,unittest_passed=tests,unittest_failed=0,
    standard_regression_tests_passed=tests,total_distinct_regression_and_targeted_tests_passed=tests,
    custom_input_execution_available=80000-blocked,prior_numerical_input_bindings_preserved=count,
    campaign_installation_verified=True,campaign_installation_checked=checked,reference_grade_summary=grades,
    source_contract_checks_passed=80000,negative_api_validation_passed=80000-n,
    unbound_repeated_nominal_numerical_execution_passes=unbound,
    model_modules_with_actual_numerical_execution=n+unbound,
    technical_focus='model validation first: unique independently specified numerical fixtures, repeated nominal API execution, and explicit fail-closed cases; preserve 95-stage solver')
(R/'status.json').write_text(json.dumps(state,indent=2)+'\n')
trace=dict(checkpoint=12,basis='Original 340 BRD requirement IDs and 80,000 allocation IDs/design/test-plan IDs preserved; no commercial qualification.',
   reference_validation=summary,grade=grades,custom_api_numerical_validation=custom,
   by_domain=dict(sorted(domain.items())),adaptive_stage_budget=95,
   source=['eda/campaign012.py','eda/campaign012_logic.py','eda/campaign.py','generate_checkpoint012.py','verify_unbound_module_execution012.py'],
   evidence='reports/model_modules_012_evidence.jsonl',
   custom_evidence='reports/model_custom_numerical_execution012.jsonl',negative_evidence='reports/model_fail_closed_012.jsonl',
   open_allocations='reports/checkpoint012_open_allocations_by_family_profile.csv',full_brd_acceptance=False)
(R/'checkpoint012_brd_trace.json').write_text(json.dumps(trace,indent=2)+'\n')
doc=f"""# EDA model full-catalog numerical validation — checkpoint 012
29 December 2026

## Measured status
| Metric | Result |
|---|---:|
| Individual Python source files | 80,000 |
| Compiled source contracts passing | 80,000 |
| Distinct allocated numerical configurations passing | {n:,} |
| Prior input bindings retained | {count:,} |
| Newly validated distinct configurations | {n-count:,} |
| Full non-nominal campaign rerun and installed | {checked:,} |
| Unbound modules numerically exercised on repeated nominal family references | {unbound:,} |
| Total modules with actual numerical execution | {n+unbound:,} |
| Remaining distinct allocation validation backlog | {80000-n:,} |
| Unsupported exact compact-device configurations | {blocked:,} |
| Fail-closed API tests with correct rejected result | {80000-n:,} |
| Model configurations with relative grade ≥80/100 | {grades['met']:,} |
| Exact or zero-reference-only numerical checks passed | {grades['relative_grade_not_defined_reference_comparison_passed']:,} |
| Minimum defined relative grade | {grades['minimum_relative_grade']:.6f}/100 |
| Complete Python regression suite | {tests}/{tests} |
| Default adaptive stage budget | 95 |
| Manufacturing-qualified models | 0 |

## What these results establish
The generated modules are allocation-specific source contracts dispatched to 400 model families, not 80,000 independent equations. {n:,} distinct immutable allocation configurations were numerically validated against explicit independent synthetic reference fixtures. The database reran the complete {checked:,}-case non-nominal reference campaign, independent of the archived prior results, and the regression suite separately verified 382 nominal families. The increment covers physical scale, numerical control, logic truth tables, throughput, synthesis, FPGA, placement, routing, EDA verification, ML and provenance orchestration; rejected candidate groups or duplicate inputs are never counted.

Every remaining executable module ({unbound:,}) ran its actual custom solver API with a complete nominal family parameter set and compared the numerical result with the previously independently defined family reference using its established tolerance. These repeated references **prove numerical execution at every implemented module's API, but deliberately do not count as a separate profile-specific reference case**. The remaining {blocked:,} modules lack authentic named model equations and reference decks and fail closed; they have no numerical validation result. All 80,000 source modules were compiled, checked, and tested, with explicit passing numerical or negative dispositions. No claim of 80,000 unique numerical model passes.

## Reproduction
Unzip the matching checkpoint and module archives in the same parent folder. From eda_python:
```sh
python -m unittest discover -s tests -v
python -m eda --db /tmp/eda012.db install-reference-campaign
python -m eda --db /tmp/eda012.db summary
python verify_unbound_module_execution012.py
python grade_model_references012.py
python -m eda adaptive-depth --backend bio-slab --max-stages 95
```
The adaptive 95-stage Bio FVM benchmark and 94-stage negative test remain unchanged. Scope is synthetic reference validation, not foundry accuracy or product signoff. Some profiles are mathematically inapplicable or finite; do not duplicate nominal or arbitrary identifier-only cases. The manual checkpoint has not merged separate scheduled source branches, which must be reconciled preserving both sets of evidence.

## Evidence files
- reports/model_modules_012_evidence.jsonl
- reports/model_modules_012_summary.json
- reports/model_custom_numerical_execution012.jsonl
- reports/model_custom_numerical_execution012_summary.json
- reports/model_fail_closed_012.jsonl
- reports/model_reference_accuracy012.csv
- reports/checkpoint012_open_allocations_by_family_profile.csv
- reports/campaign012_catalog_summary.json
- reports/test_checkpoint012_log.txt
- reports/checkpoint012_brd_trace.json
"""
(R/'checkpoint012_verification_report.md').write_text(doc)
(ROOT.parent/'outputs/EDA_Model_Validation_Report_012.md').write_text(doc)
print(json.dumps(dict(numerical=n,new=n-count,custom=unbound,actual_module_numerical=n+unbound,blocked=blocked,tests=tests,minimum_grade=grades['minimum_relative_grade']),indent=2))
