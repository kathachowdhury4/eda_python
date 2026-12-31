"""Execute all 18 native/upstream devices in DC and temperature corners.

Each row is a conformance test against an independently assembled topology
using the same engine, not an independent reference solver or a foundry signoff.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import argparse,gzip,hashlib,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from .catalog import ALL_FAMILIES,OSDI_MODELS,device,artifact
from ..upgrade078.native import compare
from ..upgrade078.dynamic import assess_ac,assess_transient

def run_dc(folder: '_EDAAny',n: 'int'=100,temperatures: 'tuple[_EDAAny, ...]'=(27.,)) -> 'dict[str, _EDAAny]':
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    tasks=[(f,t) for f in sorted(ALL_FAMILIES) for t in temperatures]
    def one(task: '_EDAAny') -> '_EDAAny':
        f,t=task
        try:
            r=compare(f,n=n,temperature=t,upstream=True)
            path=folder/(f+"_"+str(t)+".jsonl.gz")
            with gzip.open(path,"wt",compresslevel=3) as out:
                for row in r.pop("rows"):out.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
            r.update({"evidence":path.name,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"status":"pass" if r["tested"]==r["passed"]==n*n else "fail"})
        except Exception as e:r={"family":f,"temperature_C":t,"tested":0,"passed":0,"status":"execution_failure","reason":_eda_handled_error(e),"industry_qualified":False}
        print(json.dumps(r,allow_nan=False),flush=True);return r
    with ThreadPoolExecutor(max_workers=4) as pool: rows=list(pool.map(one,tasks))
    result={"families":18,"temperature_C":list(temperatures),"target_points":len(tasks)*n*n,"tested":sum(r["tested"] for r in rows),"passed":sum(r["passed"] for r in rows),"fully_passing_families":sum(all(r["status"]=="pass" for r in rows if r["family"]==f) for f in ALL_FAMILIES),"minimum_grade":min((r["minimum_integration_grade"] for r in rows if "minimum_integration_grade" in r),default=None),"industry_qualified":0,"rows":rows}
    (folder/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False));return result

def run_dynamic(folder: '_EDAAny',temperatures: 'tuple[_EDAAny, ...]'=(27.,)) -> 'dict[str, _EDAAny]':
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    tasks=[(f,t) for f in sorted(ALL_FAMILIES) for t in temperatures]
    def one(task: '_EDAAny') -> 'dict[str, _EDAAny]':
        f,t=task;d=device(f);point=[sum(d.gate_range)/2,sum(d.drain_range)/2];cases=[]
        for name,fn in (("ac",assess_ac),("transient",assess_transient)):
            for port in ("g","d"):
                try:cases.append(fn(f,point,port,upstream=True,temperature=t))
                except Exception as e:cases.append({"analysis":name,"excitation":port,"passed":False,"error":_eda_handled_error(e),"grade":0.,"points":0,"passed_points":0})
        path=folder/(f+"_"+str(t)+".json");path.write_text(json.dumps({"family":f,"temperature_C":t,"cases":cases},allow_nan=False))
        r={"family":f,"temperature_C":t,"evidence":path.name,"sha256":hashlib.sha256(path.read_bytes()).hexdigest(),"cases":[{k:c[k] for k in ("analysis","excitation","passed","grade","points","passed_points","error") if k in c} for c in cases]}
        print(json.dumps(r,allow_nan=False),flush=True);return r
    with ThreadPoolExecutor(max_workers=4) as pool:rows=list(pool.map(one,tasks))
    cases=[c for r in rows for c in r["cases"]];result={"families":18,"cases":len(cases),"passed_cases":sum(c["passed"] for c in cases),"points":sum(c["points"] for c in cases),"passed_points":sum(c["passed_points"] for c in cases),"minimum_grade":min(c["grade"] for c in cases),"industry_qualified":0,"rows":rows}
    (folder/"summary.json").write_text(json.dumps(result,indent=2,allow_nan=False));return result

def inventory() -> 'dict[_EDAAny, _EDAAny]':
    return {f:{"model":device(f).name,"release":device(f).release,"implementation":"upstream OSDI" if f in OSDI_MODELS else "ngspice native","artifact_sha256":OSDI_MODELS[f].sha256 if f in OSDI_MODELS else None,"artifact_verified":artifact(f) is not None if f in OSDI_MODELS else True,"industry_qualified":False} for f in sorted(ALL_FAMILIES)}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("kind",choices=["dc","dynamic","inventory"]);p.add_argument("output",nargs="?");p.add_argument("--n",type=int,default=100);p.add_argument("--temperatures",nargs="+",type=float,default=[27.]);a=p.parse_args()
    if a.kind=="inventory":print(json.dumps(inventory(),indent=2));raise SystemExit(0)
    if a.kind=="dc":r=run_dc(a.output,a.n,a.temperatures);ok=r["target_points"]==r["passed"]
    else:r=run_dynamic(a.output,a.temperatures);ok=r["cases"]==r["passed_cases"]
    print(json.dumps({k:v for k,v in r.items() if k!="rows"}));raise SystemExit(not ok)
