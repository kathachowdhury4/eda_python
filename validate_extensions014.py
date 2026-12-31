"""Resumable evidence for all six expanded contracts; no nominal pass padding."""
import collections,concurrent.futures,gzip,hashlib,json,os,pathlib,sys,time
from eda.family_grid import configuration,validate
from eda.family_grid_extended import STRATEGIES
ROOT=pathlib.Path(__file__).resolve().parent
def worker(args):
    family,folder=args;folder=pathlib.Path(folder);dest=folder/(family+".jsonl.gz")
    tmp=dest.with_suffix(".tmp");seen=set();counts=collections.Counter();minimum=None;failures=[]
    for s in range(1,201):
        c=configuration(family,s)
        if c.get("input_hash"):seen.add(c["input_hash"])
    start=time.monotonic()
    with gzip.open(tmp,"wt",compresslevel=3) as f:
        for slot in range(201,10001):
            try:
                c=configuration(family,slot);h=c["input_hash"]
                if h in seen:raise ValueError("Duplicate operative inputs")
                seen.add(h);v=validate(family,slot)
            except Exception as exc:
                v={"id":f"EDA4-{family}-{slot:05}","family_id":family,"passed":False,
                   "error":type(exc).__name__+": "+str(exc)[:240]}
            counts["checked"]+=1
            if v.get("passed") is True:
                counts["passed"]+=1
                grade=v.get("grade")
                if grade is None:counts["exact_or_zero_only"]+=1
                else:
                    counts["graded"]+=1;minimum=grade if minimum is None else min(minimum,grade)
            else:
                counts["failed"]+=1
                if len(failures)<5:failures.append(v)
            f.write(json.dumps(v,separators=(",",":"),allow_nan=False)+"\n")
    os.replace(tmp,dest)
    out={"family_id":family,**dict(counts),"minimum_grade":minimum,"sample_failures":failures,
         "elapsed_s":round(time.monotonic()-start,3),"evidence_sha256":hashlib.sha256(dest.read_bytes()).hexdigest()}
    (folder/(family+".json")).write_text(json.dumps(out,indent=2))
    return out
def main():
    folder=pathlib.Path(sys.argv[1]);folder.mkdir(parents=True,exist_ok=True)
    rows=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=6) as pool:
        for fut in concurrent.futures.as_completed([pool.submit(worker,(f,str(folder))) for f in STRATEGIES]):
            r=fut.result();rows.append(r);print(r["family_id"],r["checked"],r.get("passed",0),r.get("failed",0),flush=True)
    total={k:sum(r.get(k,0) for r in rows) for k in ("checked","passed","failed","graded","exact_or_zero_only")}
    total["families"]=sorted(rows,key=lambda r:r["family_id"])
    (folder/"summary.json").write_text(json.dumps(total,indent=2));print(total["checked"],total["passed"],total["failed"],flush=True)
    return int(total["failed"]>0)
if __name__=="__main__":raise SystemExit(main())
