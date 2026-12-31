"""Checkpoint 016: bounded, crash-safe campaign for previously untested families."""
import collections, concurrent.futures, gzip, hashlib, json, os, pathlib, sys, time
from resume_grid015 import BASE, META, R, load_prior
from eda.family_grid import configuration, validate, parse

OUT = R / 'family_grid_resume016'
PREVIOUS = ('family_grid_extended014', 'family_grid_resume015')
def candidates():
    completed = {p.stem for folder in PREVIOUS for p in (R/folder).glob('D??-F??.json')}
    return sorted((m['elapsed_s']/max(1,m['checked']), fid, m['untested'])
                  for fid,(_,m) in META.items()
                  if m['untested'] and fid not in completed)

def audit(fid, raw, seen, slots):
    counts=collections.Counter(); minimum=None
    for line in gzip.decompress(raw).splitlines():
        x=json.loads(line); family,slot=parse(x['id'])
        if family!=fid or slot in slots: raise ValueError('duplicate or wrong allocation')
        slots.add(slot); counts['checked']+=1
        if x.get('passed') is not True:
            counts['failed']+=1; continue
        h=x['input_hash']
        if h in seen or configuration(fid,slot)['input_hash']!=h: raise ValueError('invalid operative hash')
        if not x['checks'] or not all(q['passed'] is True for q in x['checks'].values()): raise ValueError('invalid passed checks')
        g=x['grade']
        if g is not None and not 80<=g<=100: raise ValueError('invalid grade')
        seen.add(h); counts['passed']+=1
        if g is None: counts['exact_or_zero']+=1
        else:
            counts['graded']+=1; minimum=g if minimum is None else min(minimum,g)
    return dict(counts),minimum

def execute(job):
    fid,limit=job
    seen,slots=load_prior(fid)
    f=OUT/(fid+'.jsonl.gz'); manifest=OUT/(fid+'.json')
    if manifest.exists():
        m=json.loads(manifest.read_text()); raw=f.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=m['sha256']: raise ValueError('checkpoint digest mismatch')
        counts,minimum=audit(fid,raw,seen,slots)
        if counts!=m['counts'] or minimum!=m['minimum_grade']: raise ValueError('checkpoint summary mismatch')
        return m
    start=time.monotonic(); rows=[]; original_seen=set(seen);original_slots=set(slots)
    for slot in (s for s in range(201,10001) if s not in slots):
        if len(rows)>=limit: break
        aid=f'EDA4-{fid}-{slot:05d}'
        try:
            h=configuration(fid,slot)['input_hash']
            if h in seen: raise ValueError('duplicate operative input')
            v=validate(fid,slot)
            if v['id']!=aid or v['input_hash']!=h: raise ValueError('solver identity mismatch')
            if v.get('passed') is True: seen.add(h)
        except Exception as e:
            v={'id':aid,'passed':False,'error':f'{type(e).__name__}: {str(e)[:400]}'}
        rows.append(json.dumps(v,allow_nan=False,separators=(',',':')))
    raw=gzip.compress(('\n'.join(rows)+'\n').encode(),compresslevel=3,mtime=0)
    counts,minimum=audit(fid,raw,original_seen,original_slots)
    m={'family_id':fid,'counts':counts,'minimum_grade':minimum,'sha256':hashlib.sha256(raw).hexdigest(),'elapsed_s':round(time.monotonic()-start,3)}
    tmp=f.with_suffix('.tmp');tmp.write_bytes(raw);os.replace(tmp,f)
    mt=manifest.with_suffix('.tmp');mt.write_text(json.dumps(m,indent=2));os.replace(mt,manifest)
    return m

def main():
    OUT.mkdir(exist_ok=True)
    n=int(sys.argv[1]); limit=int(sys.argv[2]); workers=int(sys.argv[3])
    jobs=[(fid,min(limit,remaining)) for _,fid,remaining in candidates() if not (OUT/(fid+'.json')).exists()][:n]
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(execute,j) for j in jobs]):
            print(json.dumps(future.result()),flush=True)
if __name__=='__main__':main()
