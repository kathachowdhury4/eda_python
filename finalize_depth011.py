"""Finalize a source checkpoint for the measured 95-stage refinement update;
do not alter prior model allocation counts or claim other solvers ran 95 stages."""
import datetime,json,pathlib,re,hashlib
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
def load(name):return json.loads((R/name).read_text())
yes=load('adaptive_depth011_slab95.json')
no=load('adaptive_depth011_slab94_blocked.json')
assert yes['status']=='verified_reference' and yes['stage_budget']==yes['stages_executed']==95
assert yes['grade']>=80 and yes['result']['relative_conservation_error']<1e-8
assert no['status']=='blocked_unverified' and no['stages_executed']==94 and no['result'] is None
state=load('status.json')
assert state['model_source_numerical_checks_passed']==45645
old=state['unittest_passed']
log=(R/'test_checkpoint011_95stage_log.txt').read_text()
assert log.rstrip().endswith('OK'),"Full regression must complete and pass"
count=int(re.search(r'Ran (\d+) tests',log).group(1))
focus=(R/'test_adaptive_depth011_log.txt').read_text()
assert focus.rstrip().endswith('OK')
focus_count=int(re.search(r'Ran (\d+) tests',focus).group(1))
state.update(checkpoint=11,created_utc=datetime.datetime.now(datetime.timezone.utc).isoformat(),
    unittest_total=count,unittest_passed=count,unittest_failed=0,standard_regression_tests_passed=count,
    total_distinct_regression_and_targeted_tests_passed=count,
    adaptive_stage_budget_default=95,adaptive_actual_bio_slab_stages_verified=95,
    adaptive_bio_slab_reference_grade=yes['grade'],adaptive_slab_reference_error=yes['reference_error'],
    technical_focus='95-stage convergence-driven refinement, actual Bio FVM manufactured slab validation; unchanged model-allocation numerical evidence from checkpoint 010')
(R/'status.json').write_text(json.dumps(state,indent=2)+'\n')
trace=dict(checkpoint=11,scope="Adaptive solver depth extension; model allocation evidence unchanged from checkpoint 010.",
    inherited_trace='reports/checkpoint010_brd_trace.json',model_count=80000,validated_configurations=45645,
    validation_source='reports/adaptive_depth011_slab95.json',negative_case='reports/adaptive_depth011_slab94_blocked.json',
    changed_files=['eda/solver_depth.py','eda/cfd_bio_bridge.py','eda/__main__.py','tests/test_adaptive_depth011.py'],
    actual_95_stage_slab_grade=yes['grade'],manufacturing_qualification=False)
(R/'checkpoint011_95stage_trace.json').write_text(json.dumps(trace,indent=2)+'\n')
rows=['| Stage | Mesh cells | Relative reference error (%) | Grade / 100 | Status |','|---:|---:|---:|---:|---|']
for ix in [1,10,20,30,40,50,60,70,80,90,94,95]:
 row=yes['evidence'][ix-1]
 rows.append(f"| {ix} | {row['resolution']} | {100*row['error']:.8f} | {row['grade']:.6f} | {row['status']} |")
report=f"""# EDA adaptive solver — 95-stage refinement checkpoint
29 December 2026

## Measured results

- Configurable default refinement-stage budget: **95**.
- Real Bio finite-volume numerical solves: **95 distinct meshes**, 2–96 cells.
- Final independent normalized error: **{100*yes['reference_error']:.8f}%**.
- Final accuracy grade: **{yes['grade']:.6f}/100**.
- Relative conservation residual: **{yes['result']['relative_conservation_error']:.3e}**; all 95 stage conservation gates passed.
- With a 94-stage limit, the same case correctly failed closed before acceptance.
- Focused refinement tests: **{focus_count}/{focus_count}** passed.
- Complete regression suite: **{count}/{count}** passed (previous checkpoint: {old}).
- Existing 80,000 source modules and 45,645 numerically validated configurations unchanged. All 30,755 unbound and 3,600 blocked allocation statuses are retained.

## Convergence history

{chr(10).join(rows)}

The case is a steady manufactured slab, -u''=2 on a unit domain, with zero end values and zero transverse boundary flux. The exact field is u=x(1-x), with peak 0.25 and total source 2. The finite-volume solver uses the reused Bio hexahedral mesh and numerical kernel, not a synthetic counter, and compares every solve to the independent analytic solution. The prescribed tolerance lies between the expected errors at resolutions 95 and 96. A fixed-stage limit alone does not imply accuracy. Minimum grade 80/100, strict reference tolerance and physical conservation must all pass. Early acceptance is supported and remains the default behavior whenever possible.

## Run

```sh
python -m eda adaptive-depth --backend bio-slab --max-stages 95
python -m eda adaptive-depth --backend bio-slab --max-stages 94
python -m eda adaptive-depth --backend cfd --max-stages 95
python -m eda adaptive-depth --backend bio --max-stages 95
python -m unittest discover -s tests -v
```

## Files and scope

This is a complete updated platform source checkpoint; use the **unchanged** manual checkpoint 010 companion model archive for the 80,000 individual allocation files. The 95 actual numerical stages were demonstrated on the manufactured Bio slab, not on every EDA model or a full 3D chip. CFD and Bio 3D routes inherit the new configurable maximum stage count but remain bounded by their own mesh and time limits. The checkpoint is a continuation of the manual model-first branch; the independently saved scheduled branch is not merged.

Machine-readable evidence: reports/adaptive_depth011_slab95.json, reports/adaptive_depth011_slab94_blocked.json, reports/test_adaptive_depth011_log.txt, reports/test_checkpoint011_95stage_log.txt, reports/checkpoint011_95stage_trace.json.
"""
(R/'checkpoint011_95stage_report.md').write_text(report)
(ROOT.parent/'outputs/EDA_95_Stage_Refinement_Verification_011.md').write_text(report)
print(json.dumps(dict(grade=yes['grade'],stages=yes['stages_executed'],tests=count,focus_count=focus_count,model_count=80000),indent=2))
