"""Complete separately accounted native compact research reference campaign."""
from __future__ import annotations
import argparse,collections,concurrent.futures,gzip,hashlib,json,os
from pathlib import Path
import time
from eda.compact_research import MODELS,validate,SLOTS

def worker(job):
    fid,folder=job;folder=Path(folder);target=folder/f"{fid}.jsonl.gz"
    tmp=folder/f".{fid}.tmp";seen=set();counts=collections.Counter();min_grade=100.;examples=[]
    start=time.monotonic()
    with gzip.open(tmp,"wt",compresslevel=3) as stream:
        for slot in range(1,SLOTS+1):
            try:
                row=validate(fid,slot)
                if row["input_hash"] in seen:raise ValueError("Duplicate operative research input")
                seen.add(row["input_hash"])
                if not row["checks"]:raise ValueError("Missing reference evidence")
            except Exception as exc:
                row={"id":f"RCD-{fid}-{slot:05d}","family_id":fid,"passed":False,
                     "error":f"{type(exc).__name__}: {str(exc)[:250]}"}
            counts["checked"]+=1
            if row["passed"] is True:
                counts["passed"]+=1
                if row["grade"] is not None:
                    counts["graded"]+=1;min_grade=min(min_grade,row["grade"])
                else:counts["exact_or_zero"]+=1
            else:
                counts["failed"]+=1
                if len(examples)<5:examples.append(row)
            stream.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
    os.replace(tmp,target)
    summary={"family_id":fid,**{k:counts[k] for k in ("checked","passed","failed","graded","exact_or_zero")},
             "minimum_numeric_grade":min_grade if counts["graded"] else None,
             "unique_input_hashes":len(seen),"failures":examples,
             "evidence_sha256":hashlib.sha256(target.read_bytes()).hexdigest(),"elapsed_s":round(time.monotonic()-start,3)}
    destination=folder/f"{fid}.json";destination.write_text(json.dumps(summary,indent=2))
    return summary

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("output");p.add_argument("--workers",type=int,default=6)
    a=p.parse_args();assert 1<=a.workers<=12
    folder=Path(a.output);folder.mkdir(parents=True,exist_ok=False);results=[]
    with concurrent.futures.ProcessPoolExecutor(max_workers=a.workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(worker,(f,str(folder))) for f in MODELS]):
            row=future.result();results.append(row)
            print(row["family_id"],row["checked"],row["passed"],row["failed"],row["minimum_numeric_grade"],flush=True)
    total={k:sum(r[k] for r in results) for k in ("checked","passed","failed","graded","exact_or_zero")}
    total["minimum_numeric_grade"]=min(r["minimum_numeric_grade"] for r in results if r["minimum_numeric_grade"] is not None)
    total["accepted_exact_allocation_count"]=0
    total["qualification"]="reduced_research_equation_comparison_only"
    total["families"]=sorted(results,key=lambda v:v["family_id"])
    (folder/"summary.json").write_text(json.dumps(total,indent=2));print(total["checked"],total["passed"],total["failed"],flush=True)
    return int(total["failed"]>0)
if __name__=="__main__":raise SystemExit(main())
