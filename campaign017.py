"""Sustained, restartable completion campaign. Atomic 500-case evidence commits."""
import collections, concurrent.futures, gzip, hashlib, json, os, pathlib, time, sys, shutil
from resume_grid016 import OUT as PREV, candidates, audit, load_prior, R
from repair_grid016 import candidates as repair_candidates
from eda.family_grid import configuration, validate, parse, repairs, strategy
from eda.catalog import hash_value
OUT=R/'family_grid_campaign017'
CHUNK=500

def read_commit(folder, fid, seen, slots):
    m=json.loads((folder/'manifest.json').read_text())
    raw=(folder/'cases.jsonl.gz').read_bytes(); delta=(folder/'repairs.json').read_bytes()
    assert m['family_id']==fid and hashlib.sha256(raw).hexdigest()==m['sha256']
    assert hashlib.sha256(delta).hexdigest()==m['repair_sha256']
    entries=json.loads(delta);table=repairs()
    for aid,entry in entries.items():
        assert parse(aid)[0]==fid
        if aid in table: assert table[aid]==entry
        else: table[aid]=entry
    counts,grade=audit(fid,raw,seen,slots)
    assert counts==m['counts'] and grade==m['minimum_grade']
    return m

def prior(fid):
    seen,slots=load_prior(fid)
    p=PREV/(fid+'.json')
    if p.exists():
        m=json.loads(p.read_text()); raw=(PREV/(fid+'.jsonl.gz')).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==m['sha256']
        c,g=audit(fid,raw,seen,slots)
        assert c==m['counts'] and g==m['minimum_grade']
    return seen,slots

def repair(fid,slot,cfg,seen):
    table=repairs();aid=cfg['id']; assert aid not in table
    for pp,ee in repair_candidates(fid,cfg['parameters'],cfg['expected']):
        try:
            pp=strategy(fid,slot).parameters(pp);h=hash_value(pp)
            if h in seen:continue
            entry={'parameters':pp,'expected':ee,'previous_duplicate_hash':cfg['input_hash'],'input_hash':h}
            table[aid]=entry
            v=validate(fid,slot)
            if v.get('passed') is True and v['input_hash']==h:
                entry.update({k:v[k] for k in ('output_hash','checks','grade','passed')})
                return v,entry
        except Exception: pass
        table.pop(aid,None)
    return {'id':aid,'family_id':fid,'passed':False,'error':'duplicate operative input; no verified alternate'},None

def commit(fid,folder,seq,rows,delta,old_seen,old_slots):
    raw=gzip.compress(('\n'.join(json.dumps(x,separators=(',',':'),allow_nan=False) for x in rows)+'\n').encode(),compresslevel=3,mtime=0)
    d=json.dumps(delta,separators=(',',':'),allow_nan=False).encode()
    c,g=audit(fid,raw,old_seen,old_slots)
    m={'family_id':fid,'batch':seq,'counts':c,'minimum_grade':g,'repairs':len(delta),'sha256':hashlib.sha256(raw).hexdigest(),'repair_sha256':hashlib.sha256(d).hexdigest()}
    dest=folder/f'{seq:05d}';tmp=folder/f'.{seq:05d}.tmp'
    if tmp.exists():shutil.rmtree(tmp)
    tmp.mkdir();(tmp/'cases.jsonl.gz').write_bytes(raw);(tmp/'repairs.json').write_bytes(d);(tmp/'manifest.json').write_text(json.dumps(m,indent=2))
    os.replace(tmp,dest)
    print(json.dumps(m),flush=True)

def run_family(job):
    fid,deadline=job;folder=OUT/fid;folder.mkdir(parents=True,exist_ok=True)
    seen,slots=prior(fid);seq=0
    for p in sorted(folder.glob('[0-9]*')):
        assert p.name==f'{seq:05d}'
        read_commit(p,fid,seen,slots);seq+=1
    pending=[s for s in range(201,10001) if s not in slots]
    for start in range(0,len(pending),CHUNK):
        if time.monotonic()>=deadline: break
        rows=[];delta={};old_seen=set(seen);old_slots=set(slots)
        for slot in pending[start:start+CHUNK]:
            if time.monotonic()>=deadline and rows:break
            aid=f'EDA4-{fid}-{slot:05d}'
            try:
                cfg=configuration(fid,slot);h=cfg['input_hash']
                if h in seen:
                    v,entry=repair(fid,slot,cfg,seen)
                    if entry is not None:delta[aid]=entry;h=v['input_hash']
                else:v=validate(fid,slot)
                if v.get('passed') is True:
                    if v['id']!=aid or v['input_hash']!=h or not v['checks'] or not all(q['passed'] is True for q in v['checks'].values()):raise ValueError('invalid solver evidence')
                    if v['grade'] is not None and not 95<=v['grade']<=100:raise ValueError('invalid grade')
                    seen.add(h)
            except Exception as e:
                v={'id':aid,'family_id':fid,'passed':False,'error':f'{type(e).__name__}: {str(e)[:300]}'}
            slots.add(slot);rows.append(v)
        if rows:
            commit(fid,folder,seq,rows,delta,old_seen,old_slots);seq+=1
    return fid

def main():
    OUT.mkdir(exist_ok=True)
    seconds=float(sys.argv[1]);workers=int(sys.argv[2]);deadline=time.monotonic()+seconds
    jobs=[]
    for t,f,n in candidates():
        p=PREV/(f+'.json')
        if p.exists():n-=json.loads(p.read_text())['counts']['checked']
        n-=sum(json.loads(x.read_text())['counts']['checked'] for x in (OUT/f).glob('[0-9]*/manifest.json'))
        if n: jobs.append((f,deadline))
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        # bounded queue: don't load families after the deadline.
        it=iter(jobs); active={pool.submit(run_family,j) for j in [next(it,None) for _ in range(min(workers,len(jobs)))] if j}
        while active:
            done,active=concurrent.futures.wait(active,return_when=concurrent.futures.FIRST_COMPLETED)
            for f in done:
                f.result()
                if time.monotonic()<deadline:
                    j=next(it,None)
                    if j:active.add(pool.submit(run_family,j))
if __name__=='__main__':main()
