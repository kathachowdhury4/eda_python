"""Parallel, auditable four-million-family numerical campaign.

Only curated recipes are run. Heavy routes are bounded per wave and explicitly
reported as remaining, rather than counted as passes. Earlier pilot inputs
are reused only if hashes agree and the immutable solver sources agree.
"""
import collections,concurrent.futures,gzip,hashlib,json,logging,pathlib,sys,time
from eda.family_grid import configuration,validate,recipe_index,summary
from eda.expansion import ranges as pilot_ranges
logging.disable(logging.CRITICAL)
ROOT=pathlib.Path(__file__).resolve().parent
BASE=collections.defaultdict(set)
for line in (ROOT/'reports/model_modules_012_evidence.jsonl').open():
    x=json.loads(line)
    if x.get('passed') is True:BASE[x['family_id']].add(x['input_hash'])
assert sum(map(len,BASE.values()))==53405
PILOT=ROOT/'reports/expansion500k_attempt2'
# Pilot evidence remains in its original namespace and is retained as such.
# Resource-heavy routes use narrowly specified full solver calls in this wave.
CAPS={f:100 for f in (
 "D18-F03","D18-F05","D18-F06","D18-F07","D18-F08","D18-F15","D18-F22",
 "D14-F01","D14-F04","D14-F13","D15-F01","D15-F03","D15-F14","D15-F15",
 "D01-F08","D04-F03","D04-F04","D04-F05","D04-F09","D08-F11","D10-F07",
 "D19-F04","D19-F05","D19-F06","D19-F07","D19-F09","D19-F08")}
CAPS.update({f:100 for f in ("D05-F01","D05-F02","D05-F03","D05-F05","D05-F06","D05-F07","D05-F08","D05-F11","D07-F01","D07-F03","D07-F04","D07-F06","D07-F20","D16-F02","D16-F10","D16-F14","D16-F15","D16-F16","D16-F17","D18-F04","D15-F02","D19-F14","D19-F16","D19-F25","D19-F02","D19-F03","D10-F01","D10-F02","D10-F03","D16-F03","D16-F05","D20-F03","D16-F18")})
CAPS.update({f:100 for f in ("D02-F07","D07-F12","D07-F13","D08-F09","D09-F05","D09-F07","D10-F06","D10-F10","D10-F19","D14-F01","D14-F02","D14-F03","D14-F18","D16-F06","D16-F08","D19-F10","D19-F12","D19-F13","D19-F18","D19-F21","D19-F24","D20-F08")})
CAPS.update({f:100 for f in ("D01-F07","D05-F04","D07-F07","D08-F01","D08-F02","D09-F04","D09-F15","D09-F16","D10-F08","D15-F09","D16-F20","D17-F17","D17-F18","D19-F23","D20-F01","D20-F04","D20-F05")})
def worker(job):
    fid,folder=job;path=pathlib.Path(folder);prior={}
    pilot=PILOT/(fid+'.jsonl.gz')
    if pilot.exists():
        with gzip.open(pilot,'rt') as reader:
            for l in reader:
                x=json.loads(l)
                if x['passed']:prior[x['input_hash']]=x
    counts=collections.Counter();seen=set();grades=[];errors=[];started=time.monotonic()
    dest=path/(fid+'.jsonl.gz')
    with gzip.open(dest,'wt',compresslevel=3) as dst:
        nmax=CAPS.get(fid,9800)
        # Pilot coordinates in heavy routes can be spread outside the first
        # 100 slots. Include all 20 (4x5) actual prior coordinates.
        selected=set(range(201,201+nmax))
        if fid in CAPS and pilot.exists():
            from eda.expansion import RESOURCE_CAP
            if fid in RESOURCE_CAP: selected.update(201+100*i+j for i in range(4) for j in range(5))
            else: selected.update(range(201,201+len(prior)))
        for slot in sorted(selected):
            try:
                c=configuration(fid,slot);h=c['input_hash']
                if h in BASE[fid] or h in seen:
                    v={'id':c['id'],'family_id':fid,'input_hash':h,'passed':False,'error':'duplicate operative inputs'}
                    counts['duplicate']+=1
                elif h in prior:
                    z=prior[h];v={**z,'id':c['id'],'retained_pilot_id':z['id']}
                    counts['retained_pilot']+=1
                else:
                    v=validate(fid,slot);counts['new_solver_executions']+=1
                seen.add(h)
            except Exception as e:
                v={'id':f'EDA4-{fid}-{slot:05d}','family_id':fid,'passed':False,'error':type(e).__name__+': '+str(e)[:240]}
            if v.get('passed') is True:
                counts['passed']+=1
                if v.get('grade') is not None:grades.append(v['grade'])
                else:counts['exact_or_zero_only']+=1
            else:
                counts['failed']+=1
                if len(errors)<5:errors.append(v)
            counts['checked']+=1
            dst.write(json.dumps(v,separators=(',',':'),allow_nan=False)+'\n')
    out={'family_id':fid,'planned':9800,**dict(counts),'graded':len(grades),
         'minimum_grade':min(grades) if grades else None,'untested':9800-counts['checked'],
         'sample_failures':errors,'elapsed_s':round(time.monotonic()-started,3),
         'evidence_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
    (path/(fid+'.json')).write_text(json.dumps(out,indent=2));return out

def main():
    path=pathlib.Path(sys.argv[1]).resolve();path.mkdir(parents=True,exist_ok=False)
    now=time.monotonic();done=[];counts=collections.Counter()
    if len(sys.argv)>2 and sys.argv[2]=="third":
        from eda.family_grid_recipes2 import recipes
        selected=recipes()
    elif len(sys.argv)>2 and sys.argv[2]=="fourth":
        from eda.family_grid_recipes3 import recipes
        selected=recipes()
    elif len(sys.argv)>2 and sys.argv[2]=="fifth":
        from eda.family_grid_recipes4 import recipes
        selected=recipes()
    else:selected=recipe_index()
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        jobs=[pool.submit(worker,(f,str(path))) for f in selected]
        for fut in concurrent.futures.as_completed(jobs):
            x=fut.result();done.append(x)
            for k in ('checked','passed','failed','duplicate','new_solver_executions','retained_pilot','untested','graded','exact_or_zero_only'):counts[k]+=x.get(k,0)
            print(x['family_id'],len(done),'checked',counts['checked'],'passed',counts['passed'],'failed',counts['failed'],'family_seconds',x['elapsed_s'],flush=True)
    gs=[x['minimum_grade'] for x in done if x['minimum_grade'] is not None]
    out={**summary(),**counts,'minimum_grade':min(gs) if gs else None,'elapsed_s':time.monotonic()-now,'families':sorted(done,key=lambda x:x['family_id']),
         'scope':'Synthetic reference comparisons, independent input hashes; not foundry signoff.'}
    (path/'summary.json').write_text(json.dumps(out,indent=2));print('FINISHED',counts,flush=True)
    return int(counts['failed']>0)
if __name__=='__main__':raise SystemExit(main())
