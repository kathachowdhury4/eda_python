"""Run all supported native families, persist per-point evidence, fail closed."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import argparse
import gzip
import hashlib
import json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from .catalog import DEVICES,UNAVAILABLE
from .native import compare

def run_campaign(output: '_EDAAny',n: 'int'=100) -> 'dict[str, _EDAAny]':
    folder=Path(output);folder.mkdir(parents=True,exist_ok=False)
    def one(family: '_EDAAny') -> '_EDAAny':
        try:
            result=compare(family,n)
            evidence=folder/(family+".jsonl.gz")
            with gzip.open(evidence,"wt",compresslevel=3) as f:
                for row in result.pop("rows"): f.write(json.dumps(row,separators=(",",":"),allow_nan=False)+"\n")
            result["evidence_sha256"]=hashlib.sha256(evidence.read_bytes()).hexdigest()
            result["status"]="native_dc_integration_pass" if result["passed"]==n*n else "native_dc_integration_failed"
        except Exception as e:
            result={"family":family,"status":"native_execution_failed","reason":_eda_handled_error(e),"tested":0,"passed":0,"industry_qualified":False}
        print(json.dumps(result,allow_nan=False),flush=True)
        return result
    with ThreadPoolExecutor(max_workers=4) as pool: results=list(pool.map(one,DEVICES))
    results += [{"family":f,"status":"blocked_missing_exact_backend","reason":v,"tested":0,"passed":0,"industry_qualified":False} for f,v in UNAVAILABLE.items()]
    totals={"target_families":18,"native_candidate_families":len(DEVICES),"native_integration_passing_families":sum(x["status"]=="native_dc_integration_pass" for x in results),"native_dc_tested":sum(x["tested"] for x in results),"native_dc_passed":sum(x["passed"] for x in results),"industry_qualified":0,"family_results":sorted(results,key=lambda x:x["family"]),"scope":"Synthetic DC bias sweep, dual topology and KCL, same native engine; not independent model release or PDK validation."}
    (folder/"summary.json").write_text(json.dumps(totals,indent=2,allow_nan=False))
    return totals

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("output");p.add_argument("--n",type=int,default=100);a=p.parse_args()
    r=run_campaign(a.output,a.n);print(json.dumps({k:v for k,v in r.items() if k!="family_results"}));raise SystemExit(r["native_dc_passed"]!=r["native_candidate_families"]*a.n*a.n)
