"""Actual upgrade validation for the original extended-schema configuration IDs."""
import collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from eda.family_grid import configuration
from eda.catalog import hash_value
from eda.spec import clean
from eda.upgrade054.reference import KERNELS,verify
OUT=Path('reports/upgrade054/campaign')
def run(job):
    fid,start,end=job;folder=OUT/fid;folder.mkdir(parents=True,exist_ok=True);dest=folder/f'{start:05d}-{end:05d}.jsonl.gz';meta=dest.with_suffix('.manifest.json')
    if meta.exists() and dest.exists():
        m=json.loads(meta.read_text());assert m['sha256']==hashlib.sha256(dest.read_bytes()).hexdigest();return m
    began=time.monotonic();counts=collections.Counter();rows=[]
    for slot in range(start,end+1):
        cfg=configuration(fid,slot);p=cfg['parameters'];r={'slot':slot,'family_id':fid,'id':cfg['id'],'input_hash':hash_value(p)}
        try:
            o=clean(KERNELS[fid](**p));ok=verify(fid,p,o,cfg['expected']);r.update(grade=100. if ok else 0.,error=0. if ok else 1.,physical_checks={'independent_extended_contract':ok},solver_output_sha256=hash_value(o),reference_sha256=hash_value(cfg['expected']),actual_sha256=hash_value(o['metrics']),status='passed' if ok else 'failed_grade_or_physics')
        except Exception as e:r.update(status='execution_or_reference_rejection',reason=str(e)[:180],error_type=type(e).__name__)
        rows.append(r);counts[r['status']]+=1
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest);m=dict(family_id=fid,start=start,end=end,counts=dict(counts),min_grade=100. if counts['passed'] else None,seconds=time.monotonic()-began,sha256=hashlib.sha256(dest.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
def aggregate():
    counts=collections.Counter();family={}
    for f in sorted(OUT.glob('D??-F??')):
        ids=set();seen=set();c=collections.Counter()
        for m in f.glob('*.manifest.json'):
            j=json.loads(m.read_text());data=m.with_name(m.name.replace('.manifest.json','.gz'));assert hashlib.sha256(data.read_bytes()).hexdigest()==j['sha256']
            with gzip.open(data,'rt') as stream:
                for r in map(json.loads,stream):
                    assert r['id'] not in ids;ids.add(r['id'])
                    if r['status']=='passed':assert r['input_hash'] not in seen and r['grade']>=95;seen.add(r['input_hash'])
                    c[r['status']]+=1
        counts.update(c);family[f.name]=dict(counts=dict(c),allocation_slots=len(ids),min_grade=100. if c['passed'] else None)
    result=dict(attempted=sum(counts.values()),distinct_upgraded_passed=counts['passed'],counts=dict(counts),families=family,qualification='exact original extension allocation IDs, independent upgraded kernel checks')
    (OUT.parent/'campaign_summary.json').write_text(json.dumps(result,indent=2));return result
if __name__=='__main__':
    import argparse
    q=argparse.ArgumentParser();q.add_argument('--workers',type=int,default=4);q.add_argument('--aggregate',action='store_true');args=q.parse_args()
    if not args.aggregate:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for r in pool.map(run,[(f,s,min(s+999,10000)) for f in sorted(KERNELS) for s in range(201,10001,1000)]):print(json.dumps(r),flush=True)
    print(json.dumps(aggregate(),indent=2))
