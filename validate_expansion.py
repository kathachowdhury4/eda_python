"""Run the entire expansion through actual registered Python solver kernels.

Results are written as independently reviewable per-family compressed JSONL.
Failing or duplicate cases are never counted as passes. Restart is explicit:
each invocation uses a new attempt directory.
"""
import concurrent.futures, collections, gzip, hashlib, json, logging, math, pathlib, sys, time
from eda.expansion import ranges, identifier, validate, summary, configuration
logging.disable(logging.CRITICAL)

ROOT=pathlib.Path(__file__).resolve().parent
BASE=set()
for line in (ROOT/'reports/model_modules_012_evidence.jsonl').open():
    row=json.loads(line)
    if row.get('passed') is True: BASE.add((row['family_id'],row['input_hash']))
assert len(BASE)==53405

def worker(task):
    f,lo,hi,folder=task; path=pathlib.Path(folder);seen=set();counts=collections.Counter()
    min_grade=None;errors=[];t=time.monotonic()
    dest=path/(f+'.jsonl.gz')
    with gzip.open(dest,'wt',compresslevel=3,encoding='utf-8') as fp:
        for n in range(lo,hi):
            aid=identifier(n)
            try:
                result=validate(aid)
                h=result['input_hash']
                if (f,h) in BASE or h in seen:
                    result['passed']=False;result['error']='duplicate operative inputs'
                    counts['duplicates']+=1
                seen.add(h)
                if result['passed']:
                    counts['pass']+=1
                    if result['grade'] is not None:
                        g=result['grade'];min_grade=g if min_grade is None else min(g,min_grade);counts['graded']+=1
                    else:counts['exact_or_zero_only']+=1
                else:
                    counts['fail']+=1
                    if len(errors)<5:errors.append(result)
            except Exception as e:
                result={'id':aid,'family_id':f,'passed':False,'error':type(e).__name__+': '+str(e)[:300]}
                counts['fail']+=1
                if len(errors)<5:errors.append(result)
            fp.write(json.dumps(result,separators=(',',':'),allow_nan=False)+'\n')
            counts['checked']+=1
    out={'family_id':f,'lo':lo,'hi':hi,'checked':counts['checked'],'passed':counts['pass'],'failed':counts['fail'],'duplicates':counts['duplicates'],'graded':counts['graded'],'exact_or_zero_only':counts['exact_or_zero_only'],'minimum_grade':min_grade,'sample_failures':errors,'seconds':round(time.monotonic()-t,3),'evidence_sha256':hashlib.sha256(dest.read_bytes()).hexdigest()}
    (path/(f+'.json')).write_text(json.dumps(out,indent=2))
    return out

def main():
    path=pathlib.Path(sys.argv[1]).resolve();path.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();results=[];total=0;p=0;f=0
    jobs=[(*r,str(path)) for r in ranges()]
    # Small actual 3D/geometry cases run early without monopolizing resources.
    jobs.sort(key=lambda r:r[2]-r[1])
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        future={pool.submit(worker,j):j for j in jobs}
        for result in concurrent.futures.as_completed(future):
            x=result.result();results.append(x);total+=x['checked'];p+=x['passed'];f+=x['failed']
            print(x['family_id'], 'checked',total,'pass',p,'fail',f,'family_seconds',x['seconds'],flush=True)
    results.sort(key=lambda x:x['lo']);assert total==500000
    graded=[x['minimum_grade'] for x in results if x['minimum_grade'] is not None]
    out={**summary(),'checked':total,'numerical_passed':p,'numerical_failed':f,'duplicate_count':sum(x['duplicates'] for x in results),'relative_grade_count':sum(x['graded'] for x in results),'exact_or_zero_only_count':sum(x['exact_or_zero_only'] for x in results),'minimum_relative_grade':min(graded) if graded else None,'elapsed_s':time.monotonic()-start,'families':results,'baseline_checked_for_duplicates':len(BASE),'scope':'Synthetic reference checks; not external or foundry signoff.'}
    (path/'summary.json').write_text(json.dumps(out,indent=2))
    print('FINISHED',total,p,f,flush=True)
    return int(f>0)
if __name__=='__main__':raise SystemExit(main())
