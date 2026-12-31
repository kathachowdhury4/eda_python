"""Independent DOP853 numerical integration against fresh actual RC kernels.
Original allocation IDs and historical input/output hashes checked exactly.
Unsigned numerical research evidence; not external organization qualification."""
from typing import Any as _EDAAny
from pathlib import Path
import json,gzip,math,time,hashlib
import numpy as np
from scipy.integrate import solve_ivp
from ..spec import require,clean
from ..catalog import hash_value
from ..family_grid import configuration
from ..upgrade035.registry import UPGRADES,observed
from .qualification import historical
FAMILIES=("D04-F06","D04-F07","D04-F08","D04-F09","D04-F12")
def run_family(fid: '_EDAAny',dest: '_EDAAny') -> 'dict[str, _EDAAny]':
    require(fid in FAMILIES,"RC comparison family");dest=Path(dest);dest.mkdir(parents=True,exist_ok=False);old=historical(fid);fn,key,*_=UPGRADES[fid]
    start=time.monotonic();total=passed=0;minimum=100.;max_error=0.;mismatch=0
    output=dest/"comparison.jsonl.gz"
    with gzip.open(output,"wt") as stream:
        for batch_start in range(1,10001,250):
            batch=[]
            for slot in range(batch_start,min(10001,batch_start+250)):
                if slot not in old:continue
                row=configuration(fid,slot);p=row["parameters"];require(row["input_hash"]==old[slot]["input_hash"] and row["id"]==old[slot]["allocation_id"],"Exact historical input drift")
                o=clean(fn(**p));actual=float(o["metrics"]["final_v"]);match=hash_value(clean(observed(fid,o,key)))==old[slot]["actual_sha256"];mismatch+=int(not match)
                end=p["duration"] if "duration" in p else p["dt"]*p["steps"];rate=end/(p["r"]*p["c"]);batch.append((slot,row["id"],row["input_hash"],actual,p["v"],p.get("x0",0.),rate,match))
            if not batch:continue
            rates=np.array([r[6] for r in batch]);target=np.array([r[4] for r in batch]);initial=np.array([r[5] for r in batch])
            ref=solve_ivp(lambda t,y:rates*(target-y),(0,1),initial,method="DOP853",rtol=1e-10,atol=1e-13)
            require(ref.success and np.isfinite(ref.y).all(),"Independent numerical convergence")
            for r,expected in zip(batch,ref.y[:,-1]):
                rel=abs(r[3]-expected)/max(abs(expected),1e-12);grade=100*max(0.,1-rel);ok=bool(grade>=95 and r[7]);total+=1;passed+=ok;minimum=min(minimum,grade);max_error=max(max_error,rel)
                stream.write(json.dumps({"allocation_id":r[1],"input_hash":r[2],"actual_V":r[3],"reference_V":float(expected),"historical_output_match":r[7],"grade":float(grade),"passed":ok},allow_nan=False)+"\n")
    summary={"family":fid,"tested":total,"passed":passed,"minimum_grade":float(minimum),"max_relative_error":float(max_error),"historical_output_mismatches":mismatch,"elapsed_s":time.monotonic()-start,"comparison_sha256":hashlib.sha256(output.read_bytes()).hexdigest(),"scope":"fresh exact kernel vs independent SciPy DOP853 numerical integration, not external signed measurement"}
    (dest/"summary.json").write_text(json.dumps(summary,indent=2));return summary
def run(dest: '_EDAAny',workers: 'int'=3) -> 'dict[str, _EDAAny]':
    from concurrent.futures import ProcessPoolExecutor
    from functools import partial
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=False)
    with ProcessPoolExecutor(max_workers=workers) as pool:
        futures=[pool.submit(run_family,f,dest/f) for f in FAMILIES];rows=[]
        for future in futures:
            r=future.result();rows.append(r);print(r,flush=True)
    report={"families":len(rows),"tested":sum(r["tested"] for r in rows),"passed":sum(r["passed"] for r in rows),"min_grade":min(r["minimum_grade"] for r in rows),"rows":rows}
    (dest/"summary.json").write_text(json.dumps(report,indent=2));return report
if __name__=="__main__":
    import sys
    print(run(sys.argv[1]))
