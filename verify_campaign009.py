"""Re-run all curated cases and verify preservation of checkpoint 008 tested inputs."""
import json,collections,logging,time
from eda.campaign import CASES,STRUCTURED,records,run_case
from eda.models import MODELS
from eda.catalog import hash_value
logging.disable(logging.CRITICAL)
from eda.module_runtime import expected_binding
bad=collections.defaultdict(list);good=collections.Counter();seen=set();old={}
for line in open('reports/model_modules_008_evidence.jsonl'):
 r=json.loads(line)
 if r['passed'] is True: old[r['allocation_id']]=r['input_hash']
start=time.time()
for m in MODELS.values(): seen.add((m.family_id,hash_value(m.parameters())))
for r in records():
 f,p=r['family_id'],r['profile_id'];k=f+'/'+p
 try:
  status,params,expect=expected_binding(r)
  # compare old exact hash before any new checks
  h=hash_value(params)
  if r['model_allocation_id'] in old and h!=old[r['model_allocation_id']]:raise ValueError('changed existing input hash')
  if (f,h) in seen:raise ValueError('duplicate parameters')
  seen.add((f,h))
  row=run_case(r)
  if not row['passed']:raise ValueError(str((row['metric'],row['expected'],row['actual']))[:180])
  good[k]+=1
 except Exception as e:
  bad[k].append([r['configuration_slot'],str(e)[:200]])
summary={'total_validated':sum(good.values()),'total_failures':sum(map(len,bad.values())),'failure_groups':{k:{'count':len(v),'sample':v[:3]} for k,v in bad.items()},'elapsed':time.time()-start,'families':len({k.split('/')[0] for k in good}),'structured_profiles':len(STRUCTURED),'scalar_families':len(CASES)}
print(json.dumps(summary,indent=2));open('reports/model_campaign009_preflight.json','w').write(json.dumps(summary,indent=2))
