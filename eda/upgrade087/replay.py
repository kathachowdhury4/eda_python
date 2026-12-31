"""Fresh historical solver execution, with atomic evidence and resumable slots.

Each accepted historical point is reconstructed, its input hash checked,
its original solver version and reference contract re-executed. Neither
stored grade nor stored output hashes count as fresh execution.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import argparse,concurrent.futures,collections,gzip,hashlib,json,os,time
from pathlib import Path
from ..spec import require,clean
from ..family_grid import configuration
from ..catalog import hash_value
from ..upgrade055.candidates import evaluate
TARGET=3800245

def source(fid: '_EDAAny',v: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    from finalize_upgrade061 import data_rows,ROOT
    from ..upgrade054.reference import KERNELS
    paths=[(v,ROOT/f'upgrade{v:03d}'/'campaign'/fid)]
    if fid in KERNELS:paths.append((54,ROOT/'upgrade054'/'campaign'/fid))
    if fid in ('D01-F06','D02-F03'):paths.append((65,ROOT/'upgrade065'/'campaign'/fid))
    accepted={}
    for version,path in paths:
        for row in data_rows(path):
            if row['status']!='passed':continue
            slot=row['slot'];require(slot not in accepted and row['grade']>=95 and all(row['physical_checks'].values()),"Canonical replay source")
            accepted[slot]=(version,row)
    return accepted

def solve(fid: '_EDAAny',version: '_EDAAny',p: '_EDAAny',cfg: '_EDAAny') -> '_EDAAny':
    if version==54:
        from ..upgrade054.reference import KERNELS,verify
        o=clean(KERNELS[fid](**p));ok=bool(verify(fid,p,o,cfg['expected']))
        return dict(status='passed' if ok else 'failed_grade_or_physics',grade=100. if ok else 0.,physical_checks={'independent_extended_contract':ok},solver_output_sha256=hash_value(o))
    if version==57:
        from ..upgrade045.more_reference import certify
        from ..upgrade057.array import farfield
        o=farfield(**p);ok=bool(certify(fid,p,o))
        return dict(status='passed' if ok else 'failed_grade_or_physics',grade=100. if ok else 0.,physical_checks={'independent_array_factor':ok},solver_output_sha256=hash_value(o))
    if version==65:
        from ..upgrade036 import registry as old
        from ..upgrade065.transport_reference import reference
        fn,key,_,_=old.CANDIDATES[fid];o=clean(fn(**p));ref,c=reference(fid,p);a=old.observe(o,key);err=old.error(a,ref);checks=old.principles(fid,p,o);checks['poisson_tail_certified']=c['poisson_tail_bound']<1e-45;grade=100*max(0.,1-err)
        return dict(status='passed' if grade>=95 and all(checks.values()) else 'failed_grade_or_physics',grade=grade,physical_checks=checks,solver_output_sha256=hash_value(o))
    return evaluate(fid,version,p)

def replay_one(fid: '_EDAAny',slot: '_EDAAny',version: '_EDAAny',old: '_EDAAny') -> 'dict[_EDAAny, _EDAAny] | None':
    try:
        cfg=configuration(fid,slot);p=cfg['parameters']
        require(p is not None and cfg['id']==old['id'] and hash_value(p)==old['input_hash'],"Historical input hash drift")
        proof=solve(fid,version,p,cfg)
        ok=proof['status']=='passed' and proof['grade']>=95 and bool(proof['physical_checks']) and all(proof['physical_checks'].values())
        return dict(slot=slot,id=cfg['id'],input_hash=old['input_hash'],version=version,grade=proof['grade'],status='passed' if ok else 'failed_grade_or_physics',output_sha256=proof['solver_output_sha256'],digest_match=proof['solver_output_sha256']==old['solver_output_sha256'])
    except Exception as e:
        return dict(slot=slot,id=old['id'],input_hash=old['input_hash'],version=version,status='execution_rejected',reason=_eda_handled_error(e)[:240])

def read_chunk(file: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    m=json.loads(file.read_text());p=file.with_suffix('.jsonl.gz')
    require(hashlib.sha256(p.read_bytes()).hexdigest()==m['sha256'],"Replay evidence corrupted")
    with gzip.open(p,'rt') as f:rows=[json.loads(s) for s in f]
    require(len(rows)==m['attempted'] and len({r['slot'] for r in rows})==len(rows),"Replay evidence count")
    return m,rows
def store(folder: '_EDAAny',rows: '_EDAAny') -> None:
    if not rows:return
    stem=f"{rows[0]['slot']:05d}-{rows[-1]['slot']:05d}"
    path=folder/(stem+'.jsonl.gz');meta=folder/(stem+'.json');require(not path.exists() and not meta.exists(),"Replay chunk collision")
    tmp=path.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=2) as f:
        for r in rows:f.write(json.dumps(r,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,path)
    counts=collections.Counter(r['status'] for r in rows);grades=[r['grade'] for r in rows if r['status']=='passed']
    m=dict(attempted=len(rows),passed=counts['passed'],counts=dict(counts),minimum_grade=min(grades,default=None),digest_mismatches=sum(r.get('digest_match') is False for r in rows),sha256=hashlib.sha256(path.read_bytes()).hexdigest())
    tmp=meta.with_suffix('.tmp');tmp.write_text(json.dumps(m));os.replace(tmp,meta)
def family(job: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    fid,v,root,deadline,limit=job;folder=Path(root)/fid;folder.mkdir(parents=True,exist_ok=True)
    if deadline and time.time()>=deadline:return dict(family=fid,new_attempted=0)
    done=set()
    for file in sorted(folder.glob('*.json')):
        _,rows=read_chunk(file);require(not done.intersection(r['slot'] for r in rows),"Duplicate replay slot");done.update(r['slot'] for r in rows)
    old=source(fid,v);require(done<=set(old),"Replay slot not canonical")
    buf=[];n=0
    for slot,(ver,row) in sorted(old.items()):
        if slot in done:continue
        if (deadline and time.time()>=deadline) or (limit and n>=limit):break
        buf.append(replay_one(fid,slot,ver,row));n+=1
        if len(buf)>=250:store(folder,buf);buf=[]
    store(folder,buf)
    return dict(family=fid,new_attempted=n,canonical=len(old))
def aggregate(root: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    root=Path(root);total=collections.Counter();minimum=None;families={};mismatch=0
    for folder in sorted(root.glob('D??-F??')):
        c=collections.Counter();seen=set();mn=None;mis=0
        for file in sorted(folder.glob('*.json')):
            m,rows=read_chunk(file)
            for r in rows:
                require(r['slot'] not in seen,"Duplicate slot in fresh campaign");seen.add(r['slot'])
                if r['status']=='passed':require(r['grade']>=95,"Historical replay gate")
            c.update(m['counts']);mis+=m['digest_mismatches']
            if m['minimum_grade'] is not None:mn=m['minimum_grade'] if mn is None else min(mn,m['minimum_grade'])
        if seen:families[folder.name]=dict(attempted=len(seen),passed=c['passed'],minimum_grade=mn,digest_mismatches=mis,counts=dict(c));total.update(c);mismatch+=mis
        if mn is not None:minimum=mn if minimum is None else min(minimum,mn)
    n=sum(total.values())
    require(n<=TARGET,"Historical replay target exceeded")
    summary=dict(target=TARGET,attempted=n,passed=total['passed'],not_attempted=TARGET-n,not_passing_or_unattempted=TARGET-total['passed'],minimum_grade=minimum,counts=dict(total),digest_mismatches=mismatch,families_with_execution=len(families),families=families,scope='Fresh replay of original canonical historical configurations against original internal reference contracts; not independent industry certification')
    (root/'summary.json').write_text(json.dumps(summary,indent=2));return summary
def run(root: '_EDAAny',workers: '_EDAAny',seconds: '_EDAAny',limit: '_EDAAny',from_family: '_EDAAny'=None) -> '_EDAAny':
    from finalize_upgrade061 import provenance
    root=Path(root);root.mkdir(parents=True,exist_ok=True);deadline=time.time()+seconds if seconds else None
    jobs=[(fid,v,str(root),deadline,limit) for fid,v in sorted(provenance().items())]
    require(len(jobs)==382,"Canonical family inventory")
    if from_family is not None:jobs=[j for j in jobs if j[0]>=from_family]
    # Schedule small batches so a finite run persists completed chunks and
    # doesn't enqueue hundreds of new jobs after deadline.
    # Keep workers occupied even when one expensive physics family takes
    # longer; enqueue only a bounded number so the deadline is enforceable.
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        it=iter(jobs);active=set()
        def submit_next() -> None:
            if deadline and time.time()>=deadline:return
            job=next(it,None)
            if job is not None:active.add(pool.submit(family,job))
        for _ in range(workers):submit_next()
        while active:
            ready,_=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
            for f in ready:
                active.remove(f);print(json.dumps(f.result()),flush=True);submit_next()
    return aggregate(root)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('output');p.add_argument('--workers',type=int,default=6);p.add_argument('--seconds',type=int,default=0);p.add_argument('--per-family-limit',type=int,default=0);p.add_argument('--aggregate',action='store_true');p.add_argument('--from-family');a=p.parse_args()
    r=aggregate(a.output) if a.aggregate else run(a.output,a.workers,a.seconds,a.per_family_limit,a.from_family)
    print(json.dumps({k:v for k,v in r.items() if k!='families'}));raise SystemExit(0 if r['attempted']==r['passed'] else 1)
