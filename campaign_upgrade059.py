import collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from eda.family_grid import configuration
from eda.catalog import hash_value
from eda.upgrade059.reference import KERNELS,verify
OUT=Path('reports/upgrade059/campaign')
def run(job):
    f,start,end=job;d=OUT/f;d.mkdir(parents=True,exist_ok=True);dest=d/f'{start:05d}-{end:05d}.jsonl.gz';meta=dest.with_suffix('.manifest.json')
    if dest.exists() and meta.exists():
        m=json.loads(meta.read_text());assert hashlib.sha256(dest.read_bytes()).hexdigest()==m['sha256'];return m
    C=collections.Counter();rows=[];started=time.monotonic()
    for slot in range(start,end+1):
        cfg=configuration(f,slot);p=cfg['parameters'];r=dict(family_id=f,id=cfg['id'],slot=slot)
        if p is None:r['status']='unbound_original_configuration'
        else:
            try:
                o=KERNELS[f](**p);ok=verify(f,p,o);r.update(input_hash=hash_value(p),status='passed' if ok else 'failed_grade_or_physics',grade=100. if ok else 0.,physical_checks={'independent_constructive_certificate':ok},solver_output_sha256=hash_value(o),reference_sha256=hash_value(cfg['expected']))
            except Exception as e:r.update(status='execution_or_reference_rejection',reason=str(e)[:120],error_type=type(e).__name__)
        rows.append(r);C[r['status']]+=1
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as stream:
        for r in rows:stream.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest);m=dict(family_id=f,start=start,end=end,counts=dict(C),min_grade=100. if C['passed'] else None,seconds=time.monotonic()-started,sha256=hashlib.sha256(dest.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
if __name__=='__main__':
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        rows=[]
        for r in pool.map(run,[(f,s,s+999) for f in KERNELS for s in range(1,10001,1000)]):print(json.dumps(r),flush=True);rows.append(r)
    C=collections.Counter();family=collections.defaultdict(collections.Counter)
    for r in rows:C.update(r['counts']);family[r['family_id']].update(r['counts'])
    result=dict(attempted=sum(C.values()),counts=dict(C),families={f:dict(c) for f,c in family.items()},qualification='same original allocation IDs; supersedes incomplete 036 proofs for these families')
    (OUT.parent/'campaign_summary.json').write_text(json.dumps(result,indent=2));print(result)
