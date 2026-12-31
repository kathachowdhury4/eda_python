"""Validate newly bound supplemental configurations only; old allocation IDs stay blocked.
Evidence is written with lineage and a new configuration ID, not a silent replacement.
"""
import argparse,collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from eda.catalog import hash_value
from eda.family_grid import allocation_id
from eda.upgrade055.candidates import proposals,evaluate
ROOT=Path('reports');OUT=ROOT/'upgrade055'/'campaign'
def jobs():
    # 048 canonical evidence only, never count the redundant parallel campaign.
    for v in list(range(36,54))+[59]:
        folder=ROOT/f'upgrade{v:03d}'/'campaign'
        for f in sorted(folder.glob('D??-F??')):
            if v==36 and f.name in ('D08-F02','D08-F08'):continue
            # 052 is eligible only after all its canonical chunks finish.
            files=list(f.glob('*.manifest.json'))
            if len(files)!=10:continue
            if any(json.loads(m.read_text())['counts'].get('unbound_original_configuration',0) for m in files):yield v,f.name
def collect(v,fid):
    source=ROOT/f'upgrade{v:03d}'/'campaign'/fid;seen=set();missing=[];seed_slots=[]
    sources=[source]
    ext=ROOT/'upgrade054'/'campaign'/fid
    if ext.exists():sources.append(ext)
    for directory in sources:
        for m in sorted(directory.glob('*.manifest.json')):
            meta=json.loads(m.read_text());d=m.with_name(m.name.replace('.manifest.json','.gz'))
            assert hashlib.sha256(d.read_bytes()).hexdigest()==meta['sha256']
            with gzip.open(d,'rt') as stream:
                for r in map(json.loads,stream):
                    if r['status']=='passed':
                        seen.add(r['input_hash']);seed_slots.append(r['slot'])
                    elif directory==source and r['status']=='unbound_original_configuration':missing.append(r['slot'])
    return seen,missing,seed_slots
def work(job):
    v,fid=job;folder=OUT/fid;folder.mkdir(parents=True,exist_ok=True);dest=folder/'supplemental.jsonl.gz';meta=folder/'manifest.json'
    if dest.exists() and meta.exists():
        m=json.loads(meta.read_text());assert m['sha256']==hashlib.sha256(dest.read_bytes()).hexdigest();return m
    began=time.monotonic();seen,missing,seeds=collect(v,fid);rows=[];passed=0;rejections=collections.Counter()
    for slot in missing:
        base=dict(family_id=fid,original_slot=slot,original_allocation_id=allocation_id(fid,slot),original_status='unbound_original_configuration',upgrade_checkpoint=v)
        found=False;attempts=0
        for p,method in proposals(fid,slot,seeds):
            h=hash_value(p)
            if h in seen:continue
            attempts+=1
            try:r=evaluate(fid,v,p)
            except Exception as e:rejections[type(e).__name__]+=1;continue
            if r['status']!='passed':rejections[r['status']]+=1;continue
            seen.add(h);passed+=1;found=True;rows.append(dict(base,**r,configuration_id=f'SUP055-{fid}-{slot:05d}',input_hash=h,parameters=p,design_method=method,attempts=attempts));break
        if not found:rows.append(dict(base,status='no_admissible_supplemental_input',attempts=attempts))
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest);m=dict(family_id=fid,checkpoint=v,original_unbound=len(missing),supplemental_passed=passed,remaining=len(missing)-passed,proposal_rejections=dict(rejections),seconds=time.monotonic()-began,sha256=hashlib.sha256(dest.read_bytes()).hexdigest());meta.write_text(json.dumps(m,indent=2));return m
def aggregate():
    families=[]
    for p in OUT.glob('*/manifest.json'):
        j=json.loads(p.read_text());assert hashlib.sha256(p.with_name('supplemental.jsonl.gz').read_bytes()).hexdigest()==j['sha256'];families.append(j)
    r=dict(families_completed=len(families),original_unbound=sum(f['original_unbound'] for f in families),supplemental_passed=sum(f['supplemental_passed'] for f in families),supplemental_remaining=sum(f['remaining'] for f in families),families=sorted(families,key=lambda f:f['family_id']),qualification='new synthetic independent-grade operating points only; original unbound allocation statuses unchanged')
    (OUT.parent/'campaign_summary.json').write_text(json.dumps(r,indent=2));return r
if __name__=='__main__':
    q=argparse.ArgumentParser();q.add_argument('--workers',type=int,default=4);q.add_argument('--aggregate',action='store_true');q.add_argument('--families',nargs='*');args=q.parse_args();OUT.mkdir(parents=True,exist_ok=True)
    if not args.aggregate:
        selected=[j for j in jobs() if not args.families or j[1] in args.families]
        with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for r in pool.map(work,selected):print(json.dumps(r),flush=True)
    print(json.dumps(aggregate(),indent=2))
