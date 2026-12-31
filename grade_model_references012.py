"""Measure per-allocation minimum relative reference score where defined.
A zero reference has no meaningful relative-error denominator. Exact categorical
reference equality and zero reference tolerance checks are reported separately.
This deliberately does not grade safety, manufacturing readiness, performance,
physical accuracy outside each fixture, or unrun allocations.
"""
import collections,csv,json,math,pathlib
from eda.solver_depth import reference_grade
root=pathlib.Path(__file__).resolve().parent/'reports'
counts=collections.Counter();minimum=100.;lowest=None
with (root/'model_modules_012_evidence.jsonl').open() as src,(root/'model_reference_accuracy012.csv').open('w') as dst:
 w=csv.writer(dst);w.writerow(['allocation_id','family_id','validation_status','relative_grade','scored_metrics','zero_reference_metrics','exact_or_non_numeric_metrics','grade_gate'])
 for line in src:
  r=json.loads(line);values=[];zero=exact=0
  if r['passed'] is True:
   for k,check in r['checks'].items():
    e,a=check['expected'],check['actual']
    if type(e) in (int,float) and type(a) in (int,float):
     if e==0:zero+=1
     else:values.append(reference_grade(abs(a-e)/abs(e)))
    else:exact+=1
   if values:
    score=min(values);gate='met' if score>=80. else 'below_minimum'
    counts['relative_scored']+=1;counts[gate]+=1
    if score<minimum:minimum=score;lowest=r['allocation_id']
   else:
    score=None;gate='relative_grade_not_defined_reference_comparison_passed';counts[gate]+=1
  else:score=None;gate='not_run' if r['passed'] is None else 'failed';counts[gate]+=1
  w.writerow([r['allocation_id'],r['family_id'],r['status'],score,len(values),zero,exact,gate])
result=dict(counts,minimum_relative_grade=minimum,minimum_grade_allocation=lowest,threshold=80.,scope='Synthetic reference comparisons; relative grade=100 * max(0, 1-|actual-reference|/|reference|), worst nonzero numeric metric per allocation. Zero and exact non-numeric metrics retain original test-specific accuracy gates. Not commercial qualification.')
(root/'model_reference_accuracy012_summary.json').write_text(json.dumps(result,indent=2))
print(json.dumps(result,indent=2))
