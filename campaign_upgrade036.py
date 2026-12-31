"""Execute actual upgraded kernels on the immutable 400 x 10,000 allocation IDs.
The original accepted-core count is not reused. Atomic per-family evidence.
A rejected or unavailable configuration is not counted. Run can be resumed.
"""
import argparse,collections,concurrent.futures,gzip,hashlib,json,os,time,traceback
from pathlib import Path
from eda.family_grid import configuration
from eda.catalog import hash_value
from eda.models import MODELS
from eda.upgrade035 import registry as old
from eda.upgrade036 import registry as new
from eda.upgrade036 import scaled,discrete,geometry
from eda.spec import clean
OUT=Path('reports/upgrade036/campaign')
def admitted():
    p=OUT.parent/'admissions.json'
    if p.exists():return set(json.loads(p.read_text()))
    allowed={fid for fid,(_,_,_,p) in new.CANDIDATES.items() if new.compare(fid,include_output=False)['comparison'][1]['eligible'] and new.compare(fid,p,include_output=False)['material_improvement']}
    return allowed|set(scaled.S)|(set(discrete.D)-{'D06-F11'})|set(geometry.G)
def one_family(job):
    fid,start,end=job;folder=OUT/fid;folder.mkdir(parents=True,exist_ok=True);dest=folder/f'{start:05d}-{end:05d}.jsonl.gz';meta=dest.with_suffix('.manifest.json')
    if dest.exists() and meta.exists():
        m=json.loads(meta.read_text())
        if hashlib.sha256(dest.read_bytes()).hexdigest()!=m['sha256']:raise ValueError('evidence corruption')
        return m
    starttime=time.monotonic();rows=[];seen=set();counts=collections.Counter();min_grade=100.
    for slot in range(start,end+1):
        r={'slot':slot,'family_id':fid}
        try:
            cfg=configuration(fid,slot);r['id']=cfg['id'];p=cfg.get('parameters')
            if p is None:
                r['status']='unbound_original_configuration';counts[r['status']]+=1;rows.append(r);continue
            if set(p)!=set(MODELS[fid].defaults):
                r['status']='incompatible_original_input_schema';counts[r['status']]+=1;rows.append(r);continue
            p=MODELS[fid].parameters(p);h=hash_value(p);r['input_hash']=h
            if h in seen:
                r['status']='duplicate_input';counts[r['status']]+=1;rows.append(r);continue
            seen.add(h)
            if fid in geometry.G:
                fn=geometry.G[fid][0];out=clean(fn(**p));ok=bool(geometry.certify(fid,p,out));ref=[True];actual=[ok];err=0. if ok else 1.;checks={'independent_geometry_and_physics':ok}
            elif fid in scaled.S:
                fn,key,_,_=scaled.S[fid];out=clean(fn(**p));ref=scaled.reference(fid,p);actual=__import__('numpy').array([out['metrics'][key]]);err=new.error(actual,ref);checks=scaled.check(fid,p,out)
            elif fid in discrete.D:
                fn=discrete.D[fid][0];out=clean(fn(**p));ok=bool(discrete.certify(fid,p,out));ref=[True];actual=[ok];err=0. if ok else 1.;checks={'exact_independent_verification':ok}
            elif fid in new.CANDIDATES:
                fn,key,_,_=new.CANDIDATES[fid];out=clean(fn(**p));ref=new.reference(fid,p);actual=new.observe(out,key);err=new.error(actual,ref);checks=new.principles(fid,p,out)
                # Strict per-observable metric.
            else:
                fn,key,_,_=old.UPGRADES[fid];out=clean(fn(**p));ref=old.reference(fid,p,out);actual=old.observed(fid,out,key);err=old.error(actual,ref);checks=old.physical(fid,p,out)
            grade=100*max(0.,1-err)
            r.update(grade=grade,error=err,physical_checks=checks,actual_sha256=hash_value(clean(actual)),reference_sha256=hash_value(clean(ref)),solver_output_sha256=hash_value(out),reference_count=len(ref))
            r['status']='passed' if grade>=95 and bool(checks) and all(checks.values()) else 'failed_grade_or_physics'
            if r['status']=='passed':min_grade=min(min_grade,grade)
        except Exception as e:r.update(status='execution_or_reference_rejection',error_type=type(e).__name__,reason=str(e)[:160])
        counts[r['status']]+=1;rows.append(r)
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest);m=dict(family_id=fid,start=start,end=end,counts=dict(counts),min_grade=min_grade if counts['passed'] else None,seconds=time.monotonic()-starttime,sha256=hashlib.sha256(dest.read_bytes()).hexdigest())
    tmp=meta.with_suffix('.tmp');tmp.write_text(json.dumps(m,indent=2));os.replace(tmp,meta)
    return m
def aggregate():
    counts=collections.Counter();family={};accepted=0
    for f in sorted(OUT.glob('D??-F??')):
        seen=set();slots=set();status=collections.Counter();min_grade=100.
        for m in sorted(f.glob('*.manifest.json')):
            v=json.loads(m.read_text());data=m.with_name(m.name.replace('.manifest.json','.gz'))
            # suffix is .jsonl.manifest.json => .jsonl.gz
            assert hashlib.sha256(data.read_bytes()).hexdigest()==v['sha256']
            with gzip.open(data,'rt') as stream:
                for r in map(json.loads,stream):
                    assert r['slot'] not in slots;slots.add(r['slot'])
                    if r['status']=='passed':
                        assert r['grade']>=95 and all(r['physical_checks'].values())
                        h=r['input_hash']
                        if h in seen:status['duplicate_across_chunks']+=1;continue
                        seen.add(h);min_grade=min(min_grade,r['grade'])
                    status[r['status']]+=1
            assert v['end']-v['start']+1==sum(v['counts'].values())
        family[f.name]=dict(counts=dict(status),min_grade=min_grade if status['passed'] else None,allocation_slots=len(slots));counts.update(status)
    r=dict(target=4000000,attempted=sum(counts.values()),distinct_upgraded_passed=counts['passed'],remaining=4000000-counts['passed'],counts=dict(counts),families=family,qualification='independent bounded upgrade comparisons only; original core evidence excluded')
    OUT.mkdir(parents=True,exist_ok=True);(OUT.parent/'campaign_summary.json').write_text(json.dumps(r,indent=2));return r
def main():
    p=argparse.ArgumentParser();p.add_argument('--workers',type=int,default=4);p.add_argument('--slots',type=int,default=10000);p.add_argument('--families',nargs='*');p.add_argument('--aggregate',action='store_true');args=p.parse_args()
    if args.aggregate:print(json.dumps(aggregate(),indent=2));return
    allf=set(old.UPGRADES)|admitted();fids=args.families or sorted(allf);assert set(fids)<=allf
    OUT.mkdir(parents=True,exist_ok=True)
    # Chunk by family, start with quick scalar methods; heavy PDE/reference families last.
    heavy={'D01-F06','D02-F03','D15-F01','D14-F02','D04-F09','D04-F08','D12-F15','D04-F07'}
    fids=sorted(fids,key=lambda x:(x in heavy,x))
    jobs=[(fid,s,min(s+999,args.slots)) for fid in fids for s in range(1,args.slots+1,1000)]
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        for r in pool.map(one_family,jobs,chunksize=1):print(json.dumps(r),flush=True)
    print(json.dumps(aggregate(),indent=2))
if __name__=='__main__':main()
