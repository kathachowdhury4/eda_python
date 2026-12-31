"""Bounded new-slot campaign; never count prior evidence or duplicate inputs."""
import collections, concurrent.futures, gzip, hashlib, json, logging, os, pathlib, sys, time, zipfile
from eda.family_grid import configuration, validate, parse, repairs
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
PRIOR=pathlib.Path(os.environ['EDA_PRIOR_EVIDENCE'])
BASE=collections.defaultdict(set)
for line in (R/'model_modules_012_evidence.jsonl').open():
    x=json.loads(line)
    if x.get('passed') is True: BASE[x['family_id']].add(x['input_hash'])
assert sum(map(len,BASE.values()))==53405
reconciled=R/'original_reconciliation015.jsonl'
if reconciled.exists():
    for x in map(json.loads,reconciled.open()):
        assert x['passed'] is True and x['input_hash'] not in BASE[x['family_id']]
        BASE[x['family_id']].add(x['input_hash'])
# Later admitted original profiles remain disjoint from all completed extensions.
for evidence in sorted(R.glob("original_profile*_evidence.jsonl")):
    with evidence.open() as stream:
        for x in map(json.loads,stream):
            assert x["passed"] is True and x["input_hash"] not in BASE[x["family_id"]]
            BASE[x["family_id"]].add(x["input_hash"])
META={}
for folder in sorted(R.glob('family_grid_attempt*')):
    if folder.is_dir():
        for path in folder.glob('D??-F??.json'):
            m=json.loads(path.read_text()); META[m['family_id']]=(folder.name,m)

def load_prior(fid):
    folder,m=META[fid]; seen=set(BASE[fid]); slots=set()
    diode={}
    with zipfile.ZipFile(PRIOR) as z:
        if fid=="D04-F10":
            # Checkpoint 013 retains independently revalidated diode rows separately.
            name="eda_python/reports/diode_sweep_revalidation.jsonl"
            manifest=json.loads(z.read("SHA256_MANIFEST.json"));verified=z.read(name)
            assert hashlib.sha256(verified).hexdigest()==manifest[name]
            diode={row["id"]:row for row in map(json.loads,verified.splitlines()) if row.get("id","").startswith("EDA4-")}
            assert len(diode)==9800
        raw=z.read(f'eda_python/reports/{folder}/{fid}.jsonl.gz')
    assert hashlib.sha256(raw).hexdigest()==m['evidence_sha256']
    for line in gzip.decompress(raw).splitlines():
        x=json.loads(line); family,slot=parse(x['id']); assert family==fid and slot not in slots
        slots.add(slot)
        if diode:
            d=diode[x['id']];assert d['input_hash']==x['input_hash'];x=d
        else:x=repairs().get(x['id'],x)
        assert x['passed'] is True and x['input_hash'] not in seen
        seen.add(x['input_hash'])
    assert len(slots)==m['checked']
    return seen,slots

def worker(job):
    fid,folder,limit=job; folder=pathlib.Path(folder); dest=folder/(fid+'.jsonl.gz'); tmp=dest.with_suffix('.tmp')
    seen,slots=load_prior(fid); counts=collections.Counter(); minimum=None; start=time.monotonic()
    with gzip.open(tmp,'wt',compresslevel=3) as stream:
        for slot in (s for s in range(201,10001) if s not in slots):
            if counts['checked']>=limit: break
            aid=f'EDA4-{fid}-{slot:05d}'
            try:
                cfg=configuration(fid,slot); h=cfg['input_hash']
                if h in seen:
                    v={'id':aid,'family_id':fid,'input_hash':h,'passed':False,'error':'duplicate operative inputs'}
                    counts['duplicate']+=1
                else:
                    v=validate(fid,slot); counts['solver_executions']+=1
                    assert v['id']==aid and v['input_hash']==h and v['checks']
                    if v.get('passed') is True:
                        assert all(q['passed'] is True for q in v['checks'].values())
                        assert v['grade'] is None or v['grade']>=80
                        seen.add(h)
            except Exception as e:
                v={'id':aid,'family_id':fid,'passed':False,'error':type(e).__name__+': '+str(e)[:500]}
            counts['checked']+=1
            if v.get('passed') is True:
                counts['passed']+=1
                g=v.get('grade')
                if g is None: counts['exact_or_zero']+=1
                else: counts['graded']+=1; minimum=g if minimum is None else min(minimum,g)
            else: counts['failed']+=1
            stream.write(json.dumps(v,separators=(',',':'),allow_nan=False)+'\n')
    os.replace(tmp,dest)
    out={'family_id':fid,**dict(counts),'minimum_grade':minimum,'prior_slots':len(slots),'elapsed_s':round(time.monotonic()-start,3),'evidence_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
    (folder/(fid+'.json')).write_text(json.dumps(out,indent=2));return out

def main():
    folder=pathlib.Path(sys.argv[1]);folder.mkdir(parents=True,exist_ok=True)
    jobs=sorted((m['elapsed_s']/m['checked'],fid,m['untested']) for fid,(_,m) in META.items() if m['untested'])
    n=int(sys.argv[2]); jobs=jobs[:n]
    with concurrent.futures.ProcessPoolExecutor(max_workers=4) as pool:
        for future in concurrent.futures.as_completed([pool.submit(worker,(fid,str(folder),limit)) for _,fid,limit in jobs if not (folder/(fid+'.json')).exists() and not (R/'family_grid_resume015'/(fid+'.json')).exists()]):
            print(json.dumps(future.result()),flush=True)
if __name__=='__main__':
    logging.disable(logging.CRITICAL)
    main()
