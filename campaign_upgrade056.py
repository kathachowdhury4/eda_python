"""18 x 10,000 upgraded reduced research configurations; never exact ledger."""
import collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from eda.compact_research import MODELS,configuration
from eda.catalog import hash_value
from eda.upgrade056.device import evaluate
from eda.upgrade056.reference import check
OUT=Path('reports/upgrade056/campaign')
def worker(job):
    f,start,end=job;folder=OUT/f;folder.mkdir(parents=True,exist_ok=True);file=folder/f'{start:05d}-{end:05d}.jsonl.gz';meta=file.with_suffix('.manifest.json')
    if file.exists() and meta.exists():
        m=json.loads(meta.read_text());assert hashlib.sha256(file.read_bytes()).hexdigest()==m['sha256'];return m
    began=time.monotonic();counts=collections.Counter();minimum=100.;rows=[]
    for slot in range(start,end+1):
        cfg=configuration(f,slot);p=cfg['parameters'];r=dict(id=f'RCD-U056-{f}-{slot:05d}',linked_research_id=cfg['id'],linked_exact_allocation_id=cfg['linked_allocation_id'],family_id=f,slot=slot,input_hash=cfg['input_hash'])
        try:
            o=evaluate(f,p);c=check(f,p,o);r.update(grade=c['grade'],physical_checks=c['checks'],solver_output_sha256=hash_value(o),reference_sha256=hash_value(c['dc_reference']),max_normalized_error=c['max_normalized_error'],status='passed' if c['passed'] else 'failed_grade_or_physics')
            if c['passed']:minimum=min(minimum,c['grade'])
        except Exception as e:r.update(status='execution_or_reference_rejection',reason=str(e)[:160],error_type=type(e).__name__)
        rows.append(r);counts[r['status']]+=1
    tmp=file.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as stream:
        for r in rows:stream.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,file);m=dict(family_id=f,start=start,end=end,counts=dict(counts),min_grade=minimum if counts['passed'] else None,seconds=time.monotonic()-began,sha256=hashlib.sha256(file.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
def aggregate():
    counts=collections.Counter();families={};min_grade=100.
    for folder in sorted(OUT.glob('D??-F??')):
        C=collections.Counter();hashes=set();slots=set();lowest=100.
        for meta in folder.glob('*.manifest.json'):
            m=json.loads(meta.read_text());data=meta.with_name(meta.name.replace('.manifest.json','.gz'));assert hashlib.sha256(data.read_bytes()).hexdigest()==m['sha256']
            with gzip.open(data,'rt') as stream:
                for r in map(json.loads,stream):
                    assert r['slot'] not in slots and r['input_hash'] not in hashes;slots.add(r['slot']);hashes.add(r['input_hash']);C[r['status']]+=1
                    if r['status']=='passed':assert r['grade']>=95 and all(r['physical_checks'].values());lowest=min(lowest,r['grade'])
        counts.update(C);min_grade=min(min_grade,lowest);families[folder.name]=dict(counts=dict(C),min_grade=lowest if C['passed'] else None)
    summary=dict(attempted=sum(counts.values()),research_passed=counts['passed'],exact_passed=0,counts=dict(counts),minimum_passing_grade=min_grade,families=families,qualification='reduced research only; 18 exact standardized families remain blocked')
    (OUT.parent/'campaign_summary.json').write_text(json.dumps(summary,indent=2));return summary
if __name__=='__main__':
    import argparse
    q=argparse.ArgumentParser();q.add_argument('--workers',type=int,default=4);q.add_argument('--aggregate',action='store_true');args=q.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    if not args.aggregate:
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for r in pool.map(worker,[(f,s,min(s+999,10000)) for f in MODELS for s in range(1,10001,1000)]):print(json.dumps(r),flush=True)
    print(json.dumps(aggregate(),indent=2))
