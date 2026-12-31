"""Re-run every D14-F20 allocation after the exact null correction."""
import collections,gzip,hashlib,json,os,concurrent.futures,time
from pathlib import Path
from eda.family_grid import configuration
from eda.catalog import hash_value
from eda.upgrade045.more_reference import certify
from eda.upgrade057.array import farfield
OUT=Path('reports/upgrade057/campaign/D14-F20')
def run(job):
    start,end=job;OUT.mkdir(parents=True,exist_ok=True);dest=OUT/f'{start:05d}-{end:05d}.jsonl.gz';meta=dest.with_suffix('.manifest.json')
    if dest.exists() and meta.exists():
        r=json.loads(meta.read_text());assert hashlib.sha256(dest.read_bytes()).hexdigest()==r['sha256'];return r
    rows=[];C=collections.Counter();began=time.monotonic()
    for slot in range(start,end+1):
        cfg=configuration('D14-F20',slot);p=cfg['parameters'];r=dict(family_id='D14-F20',slot=slot,id=cfg['id'])
        if p is None:r['status']='unbound_original_configuration'
        else:
            try:
                o=farfield(**p);ok=certify('D14-F20',p,o);r.update(input_hash=hash_value(p),grade=100. if ok else 0.,physical_checks={'independent_array_factor':ok},solver_output_sha256=hash_value(o),status='passed' if ok else 'failed_grade_or_physics')
            except Exception as e:r.update(status='execution_or_reference_rejection',reason=str(e)[:160])
        C[r['status']]+=1;rows.append(r)
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest);m=dict(family_id='D14-F20',start=start,end=end,counts=dict(C),min_grade=100. if C['passed'] else None,seconds=time.monotonic()-began,sha256=hashlib.sha256(dest.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
if __name__=='__main__':
    with concurrent.futures.ProcessPoolExecutor(max_workers=3) as pool:
        rows=[]
        for r in pool.map(run,[(s,s+999) for s in range(1,10001,1000)]):print(json.dumps(r),flush=True);rows.append(r)
    C=collections.Counter()
    for r in rows:C.update(r['counts'])
    summary=dict(family_id='D14-F20',attempted=sum(C.values()),counts=dict(C),previous_failed_slot=20,previous_passed=9919,net_new_passes=C['passed']-9919,qualification='same allocation IDs; only net new passes add to cumulative total')
    (OUT.parent.parent/'campaign_summary.json').write_text(json.dumps(summary,indent=2));print(summary)
