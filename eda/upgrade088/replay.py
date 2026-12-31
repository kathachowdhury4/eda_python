"""Resume using immutable compressed evidence; skip all prior model IDs.
Runs exactly the historical solver/reference path in U087, not a ledger audit.
Worker jobs operate on disjoint families, with atomic 250-record chunks.
"""
from typing import Any as _EDAAny
import argparse,collections,concurrent.futures,gzip,hashlib,json,os,time
from pathlib import Path
from ..upgrade087.replay import TARGET,source,replay_one,read_chunk,store,aggregate
from ..upgrade087.checkpoint import combine
from ..spec import require

def prior_index(pairs: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    masks={};counts=collections.Counter();family_counts=collections.Counter();minimum=None;diff=0
    for records,summary in pairs:
        p=Path(records);meta=json.loads(Path(summary).read_text())
        require(hashlib.sha256(p.read_bytes()).hexdigest()==meta['fresh_records_sha256'],"Prior checkpoint digest drift")
        N=0
        with gzip.open(p,'rt') as f:
            for line in f:
                row=json.loads(line);fid=row['family'];slot=row['slot'];require(1<=slot<=10000,"Slot bounds")
                mask=masks.setdefault(fid,bytearray(10001));require(not mask[slot],"Duplicate prior allocation")
                mask[slot]=1;N+=1;counts[row['status']]+=1;family_counts[fid]+=1
                if row['status']=='passed':
                    require(row['grade']>=95,"Prior replay grade gate")
                    minimum=row['grade'] if minimum is None else min(minimum,row['grade'])
                diff+=row.get('digest_match') is False
        require(N==meta['attempted'],"Prior checkpoint count mismatch")
    return masks,dict(attempted=sum(counts.values()),passed=counts['passed'],counts=dict(counts),minimum_grade=minimum,digest_mismatches=diff,family_counts=dict(family_counts))

def task(job: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    fid,v,root,deadline,prior=job;folder=Path(root)/fid;folder.mkdir(parents=True,exist_ok=True)
    if deadline and time.monotonic()>=deadline:return dict(family=fid,new_attempted=0)
    done=bytearray(prior or bytes(10001))
    for meta in sorted(folder.glob('*.json')):
        _,rows=read_chunk(meta)
        for r in rows:require(not done[r['slot']],"Prior/new overlap or repeated run slot");done[r['slot']]=1
    old=source(fid,v);require(all(not x or i in old for i,x in enumerate(done)),"Noncanonical prior allocation")
    buf=[];n=0
    for slot,(version,row) in sorted(old.items()):
        if done[slot]:continue
        if deadline and time.monotonic()>=deadline:break
        buf.append(replay_one(fid,slot,version,row));n+=1
        if len(buf)==250:store(folder,buf);buf=[]
    store(folder,buf)
    return dict(family=fid,new_attempted=n,canonical=len(old))

def run(root: '_EDAAny',pairs: '_EDAAny',workers: '_EDAAny',seconds: '_EDAAny',start: '_EDAAny'=None,end: '_EDAAny'=None) -> '_EDAAny':
    from finalize_upgrade061 import provenance
    started=time.monotonic();masks,prior=prior_index(pairs);root=Path(root);root.mkdir(parents=True,exist_ok=True)
    jobs=[];deadline=time.monotonic()+seconds if seconds else None
    for fid,v in sorted(provenance().items()):
        if start and fid<start or end and fid>end:continue
        # Avoid spending worker startup time reading fully-covered families.
        count=sum(masks.get(fid,b''))
        if count==10000:continue
        jobs.append((fid,v,str(root),deadline,bytes(masks.get(fid,bytes(10001)))))
    # Previously sampled or partially run families get priority only when they
    # are close to completion; broad round-robin domain starts maximize reuse.
    # Each family has a single writer in this invocation.
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        it=iter(jobs);active=set()
        def submit() -> None:
            if deadline and time.monotonic()>=deadline:return
            j=next(it,None)
            if j is not None:active.add(pool.submit(task,j))
        for _ in range(workers):submit()
        while active:
            ready,_=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
            for f in ready:
                active.remove(f);print(json.dumps(f.result()),flush=True);submit()
    new=aggregate(root);print(json.dumps({k:v for k,v in new.items() if k!='families'}),flush=True)
    return new

def finalize(roots: '_EDAAny',prior_pairs: '_EDAAny',records: '_EDAAny',summary: '_EDAAny') -> '_EDAAny':
    masks,prior=prior_index(prior_pairs)
    # Verify disjointness against prior before exporting the delta.
    for root in roots:
        for folder in Path(root).glob('D??-F??'):
            mask=masks.setdefault(folder.name,bytearray(10001))
            for p in folder.glob('*.json'):
                _,rows=read_chunk(p)
                for r in rows:
                    require(not mask[r['slot']],"Delta overlaps existing prior/delta")
                    mask[r['slot']]=1
    s=combine(roots,records)
    C=collections.Counter(prior['counts']);C.update(s['counts'])
    total=sum(C.values());require(total<=TARGET,"Cumulative target overflow")
    s.update(prior_attempted=prior['attempted'],prior_passed=prior['passed'],cumulative_attempted=total,cumulative_passed=C['passed'],cumulative_unattempted=TARGET-total,cumulative_not_passing=TARGET-C['passed'],cumulative_counts=dict(C),cumulative_minimum_grade=min(x for x in [prior['minimum_grade'],s['minimum_grade']] if x is not None),cumulative_digest_mismatches=prior['digest_mismatches']+s['digest_mismatches'])
    Path(summary).write_text(json.dumps(s,indent=2));return s
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('--prior',nargs=2,action='append',required=True,metavar=('RECORDS','SUMMARY'));p.add_argument('--workers',type=int,default=7);p.add_argument('--seconds',type=int,default=0);p.add_argument('--from-family');p.add_argument('--through-family');a=p.parse_args()
    r=run(a.root,a.prior,a.workers,a.seconds,a.from_family,a.through_family);raise SystemExit(int(r['attempted']!=r['passed']))
