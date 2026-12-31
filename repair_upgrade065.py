"""Retest exact six configurations previously rejected by reference mesh bound."""
import gzip,json,hashlib
from pathlib import Path
from eda.family_grid import configuration
from eda.catalog import hash_value
from eda.spec import clean
from eda.upgrade036 import registry as old
from eda.upgrade065.transport_reference import reference
OUT=Path('reports/upgrade065/campaign')
rows=[]
for fid in ('D01-F06','D02-F03'):
    d=OUT/fid;d.mkdir(parents=True,exist_ok=True);records=[]
    fn,key,_,_=old.CANDIDATES[fid]
    for slot in (98,99,100):
        cfg=configuration(fid,slot);p=cfg['parameters'];o=clean(fn(**p));ref,c=reference(fid,p);a=old.observe(o,key);err=old.error(a,ref);checks=old.principles(fid,p,o);checks['poisson_tail_certified']=c['poisson_tail_bound']<1e-45;grade=100*max(0.,1-err);ok=grade>=95 and all(checks.values())
        r=dict(family_id=fid,slot=slot,id=cfg['id'],input_hash=hash_value(p),status='passed' if ok else 'failed_grade_or_physics',grade=grade,error=err,physical_checks=checks,actual_sha256=hash_value(clean(a)),reference_sha256=hash_value(clean(ref)),solver_output_sha256=hash_value(o),reference_certificate=c,previous_status='execution_or_reference_rejection',previous_reason='independent reference mesh bound');records.append(r);rows.append(r);print(fid,slot,grade,ok,flush=True)
    data=d/'00098-00100.jsonl.gz'
    with gzip.open(data,'wt',compresslevel=3) as f:
        for r in records:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    m=dict(family_id=fid,start=98,end=100,counts={'passed':sum(r['status']=='passed' for r in records)},sha256=hashlib.sha256(data.read_bytes()).hexdigest(),min_grade=min(r['grade'] for r in records));data.with_suffix('.manifest.json').write_text(json.dumps(m,indent=2))
summary=dict(attempted=len(rows),passed=sum(r['status']=='passed' for r in rows),min_grade=min(r['grade'] for r in rows),qualification='same exact configurations, independent reference capacity extended; previous rejection retained in original evidence')
(OUT.parent/'summary.json').write_text(json.dumps(summary,indent=2));assert summary['passed']==6
