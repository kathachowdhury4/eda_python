"""Re-run all 19,755 previously unbound planning allocations against actual upgraded kernels.
Historical source remains immutable. Validated supplemental points become
explicit versioned bindings, not new extra points and not historical tests.
"""
import collections,concurrent.futures,csv,gzip,hashlib,json,os,time
from pathlib import Path
from eda.family_grid import all_families,originals,allocation_id
from eda.catalog import hash_value
from eda.upgrade055.candidates import evaluate
ROOT=Path('reports');OUT=ROOT/'upgrade076';B=OUT/'bindings'
INDEX={f:i for i,f in enumerate(all_families())}
def annual_rows(fid):
    source=ROOT/'upgrade055'/'campaign'/fid
    m=json.loads((source/'manifest.json').read_text());p=source/'supplemental.jsonl.gz';assert hashlib.sha256(p.read_bytes()).hexdigest()==m['sha256']
    with gzip.open(p,'rt') as stream:rows=list(map(json.loads,stream))
    assert len(rows)==m['original_unbound']==m['supplemental_passed']
    return rows,m
def worker(fid):
    folder=B/fid;folder.mkdir(parents=True,exist_ok=True);fp=folder/'bindings.jsonl.gz';mf=folder/'manifest.json';failed_path=folder/'failures.json'
    if fp.exists() and mf.exists():
        old=json.loads(mf.read_text());assert hashlib.sha256(fp.read_bytes()).hexdigest()==old['sha256']
        if old['failed']==0:return old
    t=time.monotonic();rows,meta=annual_rows(fid);new=[];fail=[];seen=set()
    for r in rows:
        s=r['original_slot'];aid=allocation_id(fid,s);record=originals()[INDEX[fid]*200+s-1]
        assert aid==r['original_allocation_id']==record['model_allocation_id'] and r['status']=='passed' and r['original_status']=='unbound_original_configuration'
        # The original record was a planning-only placeholder. Do not allow
        # replacement of any historical concrete input or expected reference.
        assert record['parameter_values'] is None and record['source_reference'] is None
        p=r['parameters'];h=hash_value(p);assert h==r['input_hash'] and h not in seen;seen.add(h)
        base={'allocation_id':aid,'binding_id':aid+'-U076','binding_revision':'U076','historical_profile_id':record['profile_id'],'historical_profile_name':record['profile_name'],'historical_record_sha256':hash_value(record),'superseded_supplemental_id':r['configuration_id'],'profile_qualification':'original profile intent not independently established by revised substitute operating point','family_id':fid,'slot':s,'parameters':p,'input_hash':h,'solver_checkpoint':r['upgrade_checkpoint'],'design_method':r['design_method'],'qualification':'new scoped family operating-point binding; not historical exact configuration, original profile certification or external industry certification'}
        try:
            proof=evaluate(fid,r['upgrade_checkpoint'],p)
            if proof['status']!='passed' or proof['grade']<95 or not all(proof['physical_checks'].values()):raise ValueError('Independent qualification gate')
            new.append(dict(base,**proof))
        except Exception as ex:fail.append(dict(allocation_id=aid,error_type=type(ex).__name__,reason=str(ex)[:150]))
    temp=fp.with_suffix('.tmp')
    with gzip.open(temp,'wt',compresslevel=3) as f:
        for r in new:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(temp,fp);failed_path.write_text(json.dumps(fail,indent=2));m={'family_id':fid,'attempted':len(rows),'passed':len(new),'failed':len(fail),'minimum_grade':min((r['grade'] for r in new),default=None),'sha256':hashlib.sha256(fp.read_bytes()).hexdigest(),'seconds':time.monotonic()-t};mf.write_text(json.dumps(m,indent=2));return m
def main():
    import argparse
    ap=argparse.ArgumentParser();ap.add_argument('--workers',type=int,default=4);args=ap.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    ids=sorted(p.name for p in (ROOT/'upgrade055'/'campaign').iterdir() if (p/'manifest.json').exists())
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for m in pool.map(worker,ids):print(json.dumps(m),flush=True)
    rows=[json.loads(p.read_text()) for p in B.glob('*/manifest.json')];assert len(rows)==len(ids)
    summary={'families':len(rows),'attempted':sum(x['attempted'] for x in rows),'passed':sum(x['passed'] for x in rows),'failed':sum(x['failed'] for x in rows),'minimum_grade':min(x['minimum_grade'] for x in rows if x['minimum_grade'] is not None),'historical_exact_original_unchanged':True,'superseded_supplemental_count':sum(x['passed'] for x in rows),'qualification':'newly executable original planning-ID revision, no additional point count, original historical profiles remain separately unqualified'}
    assert summary['attempted']==19755;(OUT/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2),flush=True)
    return int(summary['failed']>0)
if __name__=='__main__':raise SystemExit(main())
