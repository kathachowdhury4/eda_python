"""Disjoint slot-range scheduler for U087 historical re-execution.

Prior checkpoint masks are verified once; completed families are skipped using
the canonical manifest counts, incomplete families are independently read and
executed in bounded ranges. All output rows are grade/physics-gated by replay_one.
"""
from typing import Any as _EDAAny
import argparse,collections,concurrent.futures,functools,gzip,hashlib,json,os,time
from pathlib import Path
from ..spec import require
from ..upgrade087.replay import TARGET,source,replay_one,read_chunk,store
from ..upgrade088.replay import prior_index

@functools.lru_cache(maxsize=2)
def cached_source(fid: '_EDAAny',v: '_EDAAny') -> '_EDAAny':return source(fid,v)

def canonical_counts() -> 'tuple[_EDAAny, ...]':
    from finalize_upgrade061 import provenance,ROOT
    from ..upgrade054.reference import KERNELS
    versions=provenance();counts={}
    for fid,v in versions.items():
        paths=[ROOT/f'upgrade{v:03d}'/'campaign'/fid]
        if fid in KERNELS:paths.append(ROOT/'upgrade054'/'campaign'/fid)
        if fid in ('D01-F06','D02-F03'):paths.append(ROOT/'upgrade065'/'campaign'/fid)
        counts[fid]=sum(json.loads(p.read_text())['counts'].get('passed',0) for folder in paths for p in folder.glob('*.manifest.json'))
    require(sum(counts.values())==TARGET,"Canonical manifest universe mismatch")
    return versions,counts

def jobs_for(versions: '_EDAAny',counts: '_EDAAny',masks: '_EDAAny',root: '_EDAAny',seconds: 'int'=0,block: 'int'=2500,prior_masks: '_EDAAny'=None) -> 'list[_EDAAny]':
    deadline=time.monotonic()+seconds if seconds else None
    jobs=[]
    for fid in sorted(versions):
        done=bytes(masks.get(fid,bytearray(10001)));n=sum(done);require(n<=counts[fid],"Prior count exceeds canonical")
        if n==counts[fid]:continue
        for lo in range(1,10001,block):
            hi=min(10000,lo+block-1)
            if all(done[lo:hi+1]):continue
            original=done if prior_masks is None else bytes(prior_masks.get(fid,bytearray(10001)))
            jobs.append((fid,versions[fid],str(root),deadline,original,lo,hi,counts[fid]))
    # Submit contiguous ranges for each family, so the expensive families can
    # use multiple workers instead of blocking one worker for the entire tail.
    return jobs

def run_range(job: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    fid,v,root,deadline,mask,lo,hi,expected=job
    if deadline and time.monotonic()>=deadline:return dict(family=fid,lo=lo,hi=hi,attempted=0,skipped_deadline=True)
    old=cached_source(fid,v);require(len(old)==expected and all(not bit or i in old for i,bit in enumerate(mask)),"Canonical slot drift")
    folder=Path(root)/fid;folder.mkdir(parents=True,exist_ok=True)
    done=bytearray(mask)
    for p in sorted(folder.glob('*.json')):
        a,b=map(int,p.stem.split('-'))
        if a>hi or b<lo:continue
        _,rows=read_chunk(p)
        for r in rows:
            require(lo<=r['slot']<=hi and not done[r['slot']],"Range overlap");done[r['slot']]=1
    buf=[];n=0
    for slot in range(lo,hi+1):
        if slot not in old or done[slot]:continue
        if deadline and time.monotonic()>=deadline:break
        ver,row=old[slot];buf.append(replay_one(fid,slot,ver,row));n+=1
        if len(buf)==250:store(folder,buf);buf=[]
    store(folder,buf)
    return dict(family=fid,lo=lo,hi=hi,attempted=n)

def seal(root: '_EDAAny',masks: '_EDAAny',prior: '_EDAAny',records: '_EDAAny',summary: '_EDAAny',counts: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    root=Path(root);records=Path(records);records.parent.mkdir(parents=True,exist_ok=True)
    total=collections.Counter();families={};minimum=None;diff=0
    tmp=records.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as out:
        for folder in sorted(root.glob('D??-F??')):
            fid=folder.name;require(fid in counts,"Unknown family")
            mask=masks.setdefault(fid,bytearray(10001));accepted={}
            for p in sorted(folder.glob('*.json')):
                _,rows=read_chunk(p)
                for r in rows:
                    slot=r['slot'];require(1<=slot<=10000 and not mask[slot],"Prior/new or range overlap");mask[slot]=1;accepted[slot]=r
            require(sum(mask)<=counts[fid],"Family count overflow")
            C=collections.Counter();grades=[];d=0
            for slot,r in sorted(accepted.items()):
                out.write(json.dumps(dict(family=fid,**r),separators=(',',':'),allow_nan=False)+'\n')
                C[r['status']]+=1;d+=r.get('digest_match') is False
                if r['status']=='passed':require(r['grade']>=95,"Grade gate");grades.append(r['grade'])
            if accepted:
                mn=min(grades,default=None);families[fid]=dict(attempted=len(accepted),passed=C['passed'],minimum_grade=mn,digest_mismatches=d,counts=dict(C));total.update(C);diff+=d
                if mn is not None:minimum=mn if minimum is None else min(minimum,mn)
    os.replace(tmp,records)
    n=sum(total.values());cum=collections.Counter(prior['counts']);cum.update(total)
    require(sum(cum.values())==sum(sum(m) for m in masks.values())<=TARGET,"Cumulative mask count")
    s=dict(target=TARGET,attempted=n,passed=total['passed'],counts=dict(total),minimum_grade=minimum,digest_mismatches=diff,duplicate_executions_excluded=0,families_with_execution=len(families),fresh_records_sha256=hashlib.sha256(records.read_bytes()).hexdigest(),families=families,prior_attempted=prior['attempted'],prior_passed=prior['passed'],cumulative_attempted=sum(cum.values()),cumulative_passed=cum['passed'],cumulative_unattempted=TARGET-sum(cum.values()),cumulative_not_passing=TARGET-cum['passed'],cumulative_counts=dict(cum),cumulative_minimum_grade=min(x for x in (prior['minimum_grade'],minimum) if x is not None),cumulative_digest_mismatches=prior['digest_mismatches']+diff,remaining_by_family={f:counts[f]-sum(masks.get(f,b'')) for f in sorted(counts) if counts[f]>sum(masks.get(f,b''))},earlier_U086_fresh_passed=199755,total_program_fresh_passed=199755+cum['passed'],total_program_fresh_remaining=4000000-199755-cum['passed'],scope="Fresh historical solver re-execution, internal numerical and physical contracts; not industrial qualification")
    Path(summary).write_text(json.dumps(s,indent=2));return s

def run(root: '_EDAAny',pairs: '_EDAAny',records: '_EDAAny',summary: '_EDAAny',workers: 'int'=8,seconds: 'int'=0,block: 'int'=2500) -> '_EDAAny':
    root=Path(root);root.mkdir(parents=True,exist_ok=True)
    versions,counts=canonical_counts();masks,prior=prior_index(pairs)
    require(set(masks)<=set(counts),"Unknown prior family")
    # Existing same-run chunks guide scheduling on restart, but only the
    # immutable prior masks are passed to the worker and final seal.
    planned={f:bytearray(m) for f,m in masks.items()}
    existing=0
    for folder in root.glob('D??-F??'):
        require(folder.name in counts,"Unknown resumed family")
        m=planned.setdefault(folder.name,bytearray(10001))
        for p in folder.glob('*.json'):
            _,rows=read_chunk(p)
            for row in rows:
                slot=row['slot'];require(1<=slot<=10000 and not m[slot],"Repeated resumed slot");m[slot]=1;existing+=1
    jobs=jobs_for(versions,counts,planned,root,seconds,block,prior_masks=masks)
    print(json.dumps(dict(stage='planned',remaining=TARGET-prior['attempted']-existing,families=sum(sum(planned.get(f,b''))<counts[f] for f in counts),jobs=len(jobs),workers=workers)),flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(run_range,j) for j in jobs]):
            print(json.dumps(future.result()),flush=True)
    result=seal(root,masks,prior,records,summary,counts)
    print(json.dumps({k:v for k,v in result.items() if k!='families'}),flush=True)
    return result

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('--prior',nargs=2,action='append',required=True);p.add_argument('--records',required=True);p.add_argument('--summary',required=True);p.add_argument('--workers',type=int,default=8);p.add_argument('--seconds',type=int,default=0);p.add_argument('--block',type=int,default=2500);a=p.parse_args();r=run(a.root,a.prior,a.records,a.summary,a.workers,a.seconds,a.block);raise SystemExit(int(r['attempted']!=r['passed']))
