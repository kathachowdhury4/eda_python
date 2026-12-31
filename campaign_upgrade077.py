"""180,000 actual U077 model operating-point comparisons, one ID per row."""
import argparse,collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from eda.compact_research import MODELS,configuration
from eda.catalog import hash_value
from eda.upgrade077.device import evaluate
from eda.upgrade077.reference import check
OUT=Path('reports/upgrade077/campaign')
def worker(job):
    f,start,end=job;folder=OUT/f;folder.mkdir(parents=True,exist_ok=True);data=folder/f'{start:05d}-{end:05d}.jsonl.gz';meta=data.with_suffix('.manifest.json')
    if data.exists() and meta.exists():
        m=json.loads(meta.read_text());assert hashlib.sha256(data.read_bytes()).hexdigest()==m['sha256']
        if m['counts'].get('passed',0)==end-start+1:return m
    t=time.monotonic();rows=[];counts=collections.Counter();lowest=100.
    for slot in range(start,end+1):
        cfg=configuration(f,slot);p=cfg['parameters'];frequency=1e6*(1+(slot-1)%100)
        row={'id':f'RCD-U077-{f}-{slot:05d}','family_id':f,'slot':slot,'linked_exact_allocation_id':cfg['linked_allocation_id'],'linked_research_id':cfg['id'],'input_hash':cfg['input_hash'],'frequency_hz':frequency}
        try:
            o=evaluate(f,p,frequency);r=check(f,p,o)
            row.update(grade=r['grade'],physical_checks=r['checks'],max_normalized_error=r['max_normalized_error'],solver_output_sha256=hash_value(o),reference_sha256=hash_value(r['reference_state']),status='passed' if r['passed'] else 'failed_grade_or_physics')
            if r['passed']:lowest=min(lowest,r['grade'])
        except Exception as e:row.update(status='execution_or_reference_rejection',error_type=type(e).__name__,reason=str(e)[:150])
        counts[row['status']]+=1;rows.append(row)
    temp=data.with_suffix('.tmp')
    with gzip.open(temp,'wt',compresslevel=3) as fp:
        for row in rows:fp.write(json.dumps(row,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(temp,data);m=dict(family_id=f,start=start,end=end,counts=dict(counts),min_grade=lowest if counts['passed'] else None,seconds=time.monotonic()-t,sha256=hashlib.sha256(data.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
def aggregate():
    counts=collections.Counter();families={};low=100.
    for d in sorted(OUT.glob('D??-F??')):
        C=collections.Counter();seen=set();slots=set();minimum=100.
        for m in sorted(d.glob('*.manifest.json')):
            j=json.loads(m.read_text());p=m.with_name(m.name.replace('.manifest.json','.gz'));assert hashlib.sha256(p.read_bytes()).hexdigest()==j['sha256']
            with gzip.open(p,'rt') as fp:
                for r in map(json.loads,fp):
                    assert r['slot'] not in slots and r['input_hash'] not in seen;slots.add(r['slot']);seen.add(r['input_hash']);C[r['status']]+=1
                    if r['status']=='passed':assert r['grade']>=95 and all(r['physical_checks'].values());minimum=min(minimum,r['grade'])
        counts.update(C);low=min(low,minimum);families[d.name]={'counts':dict(C),'min_grade':minimum if C['passed'] else None}
    r={'families':families,'attempted':sum(counts.values()),'research_passed':counts['passed'],'exact_standardized_passed':0,'counts':dict(counts),'minimum_passing_grade':low,'qualification':'Original reduced charge and junction research upgrade, not standardized external compact release.'}
    (OUT.parent/'summary.json').write_text(json.dumps(r,indent=2));return r
def main():
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);p.add_argument('--aggregate',action='store_true');a=p.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    if not a.aggregate:
        with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as pool:
            for row in pool.map(worker,[(f,s,s+999) for f in MODELS for s in range(1,10001,1000)]):print(json.dumps(row),flush=True)
    r=aggregate();print(json.dumps(r,indent=2),flush=True);return int(r['research_passed']!=180000)
if __name__=='__main__':raise SystemExit(main())
