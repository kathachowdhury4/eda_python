"""Check only new profile fixtures against independent oracles and prior hashes."""
import json,logging,collections,time
from eda.campaign import records,run_case
from eda.catalog import hash_value
from eda.module_runtime import expected_binding
logging.disable(logging.CRITICAL)
old={};seen=set();groups=collections.defaultdict(list)
for line in open('reports/model_modules_009_evidence.jsonl'):
 x=json.loads(line)
 if x['passed'] is True:
  old[x['allocation_id']]=x['input_hash'];seen.add((x['family_id'],x['input_hash']))
good=collections.Counter();bad=collections.defaultdict(list)
start=time.time()
for r in records():
 fid,pid,s=r['family_id'],r['profile_id'],r['configuration_slot'];k=fid+'/'+pid
 try:
  status,p,e=expected_binding(r)
  h=hash_value(p)
  if r['model_allocation_id'] in old:
   if h!=old[r['model_allocation_id']]: raise RuntimeError('PRIOR_INPUT_CHANGED')
   continue
  if (fid,h) in seen:raise ValueError('duplicate parameters')
  row=run_case(r)
  if not row['passed']:raise ValueError(str((row['metric'],row['expected'],row['actual']))[:180])
  seen.add((fid,h));good[k]+=1
 except Exception as ex:bad[k].append([s,str(ex)[:200]])
summary={'new_pass':sum(good.values()),'new_fail':sum(map(len,bad.values())),'pass_groups':dict(good),'failure_groups':{k:{"count":len(v),"sample":v[:3]} for k,v in bad.items()},"elapsed":time.time()-start}
print(json.dumps(summary,indent=2));open('reports/model_campaign010_preflight.json','w').write(json.dumps(summary,indent=2))
