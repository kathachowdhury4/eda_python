"""Re-execute new original references and verify all old bindings remain identical."""
import json,pathlib,hashlib,collections,logging,math
from eda.family_grid import originals,configuration,validate,parse,all_families
from eda.module_runtime import expected_binding
from eda.catalog import hash_value
logging.disable(logging.CRITICAL)
R=pathlib.Path(__file__).parent/'reports'
r=json.loads((R/'reconciliation015.json').read_text()); allowed=set(r['candidate_original_ids']); new=[]
old={x['allocation_id']:x for x in map(json.loads,(R/'model_modules_012_evidence.jsonl').open()) if x.get('passed') is True}
for rec in originals():
    aid=rec['model_allocation_id']
    if aid in old:
        s,p,e=expected_binding(rec); assert hash_value(p)==old[aid]['input_hash'],aid
    elif aid in allowed:
        f,slot=parse(aid); result=validate(f,slot);assert result['passed'] is True,aid
        grades=[max(0.,100*(1-abs(q['actual']-q['expected'])/abs(q['expected']))) for q in result['checks'].values() if type(q['actual']) in (float,int) and type(q['expected']) in (float,int) and q['expected']]
        result['grade']=min(grades) if grades else None
        assert result['grade'] is None or result['grade']>=80
        new.append(result)
assert len(new)==len(allowed)
(R/'original_reconciliation015.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'),allow_nan=False)+'\n' for x in new))
r.update({'original_prior_bindings_verified':len(old),'new_original_passes':len(new),'new_graded':sum(x['grade'] is not None for x in new),'new_minimum_grade':min(x['grade'] for x in new if x['grade'] is not None)})
(R/'reconciliation015.json').write_text(json.dumps(r,indent=2));print({k:v for k,v in r.items() if k!='candidate_original_ids'})
