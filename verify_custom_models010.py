"""Exercise explicit custom input execution for every family, retaining scoped evidence."""
import json,logging,collections
from eda.catalog import DATA
from eda.models import MODELS
from eda.module_runtime import expected_binding,solve_custom,validate_custom,custom_input_template
from eda.spec import UnsupportedError
logging.disable(logging.CRITICAL)
seen=set();counts=collections.Counter()
with open('reports/custom_execution010_family_evidence.jsonl','w') as out:
 for l in (DATA/'model_configuration_design_trace.jsonl').open():
  r=json.loads(l);fid=r['family_id']
  if r['profile_id']!='P01' or r['configuration_slot']!=2 or fid in seen:continue
  seen.add(fid);status,p,e=expected_binding(r)
  a=custom_input_template(r,status,p,e)
  if fid in MODELS:
   m=MODELS[fid]
   try:
    # Explicit supplied reference uses exactly same tolerance as nominal family check.
    # The custom API caps tolerance above 1%; nominal approximate models can still
    # be smoke-tested using actual solver output without claiming a verification.
    run=solve_custom(r,status,p,e,a['example_parameters'])
    assert run['family_id']==fid and run['qualification']=='not_qualified'
    counts['execution_passed']+=1;z=dict(family=fid,status='custom_execution_passed',input_hash=run['input_hash'],output_hash=run['output_hash'])
   except Exception as ex:counts['failed']+=1;z=dict(family=fid,status='failed',error=str(ex))
  else:
   try:solve_custom(r,status,p,e,{})
   except UnsupportedError:counts['blocked_as_expected']+=1;z=dict(family=fid,status='blocked_as_expected')
   else:counts['failed']+=1;z=dict(family=fid,status='failed_open')
  out.write(json.dumps(z)+'\n')
assert len(seen)==400
print(json.dumps(dict(counts),indent=2))
assert not counts['failed']
