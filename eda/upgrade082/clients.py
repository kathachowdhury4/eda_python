"""10,000 synthetic client jobs, 25 unique configurations for every family.
Each model is freshly executed and independently checked. Core is preferred
unless it fails the common reference or upgrade halves its substantive error.
Compact native releases have separate integration tests, not a fake core
comparison to a reduced algebraic device. Logical multi-model orchestration
reuses verified immutable results; it does not pretend arbitrary models share
a physical interface.
"""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import collections,concurrent.futures,gzip,hashlib,importlib,json,time
from pathlib import Path
import numpy as np
from ..spec import require,clean
from ..catalog import hash_value
from ..family_grid import all_families,configuration,strategy
from ..models import MODELS
from ..upgrade055.candidates import evaluate
from ..upgrade079.catalog import ALL_FAMILIES,device
from ..upgrade078.native import compare as native_compare
from ..upgrade036 import registry as r36,scaled,discrete,geometry
from ..upgrade035 import registry as r35
from ..upgrade054.reference import KERNELS as EXT,verify as ext_verify
from ..upgrade059.reference import KERNELS as FIX,verify as fix_verify

SLOTS=[201+i*391 for i in range(25)]
def proof_core(fid: '_EDAAny',version: '_EDAAny',p: '_EDAAny',o: '_EDAAny') -> 'tuple[_EDAAny, ...]':
    if version==59:return (0. if fix_verify(fid,p,o) else 1.),{"exact":bool(fix_verify(fid,p,o))}
    if fid in EXT and set(p)==set(strategy(fid,201).defaults):
        ok=bool(ext_verify(fid,p,o));return (0. if ok else 1.),{"extended":ok}
    if version==57:
        from ..upgrade045.more_reference import certify
        ok=bool(certify(fid,p,o));return (0. if ok else 1.),{"array_factor":ok}
    if version==36:
        for registry in (geometry,discrete):
            if fid in (registry.G if registry is geometry else registry.D):
                ok=bool(registry.certify(fid,p,o));return (0. if ok else 1.),{"geometry_or_exact":ok}
        if fid in scaled.S:
            key=scaled.S[fid][1];return r36.error(np.array([o["metrics"][key]]),scaled.reference(fid,p)),scaled.check(fid,p,o)
        if fid in r36.CANDIDATES:
            key=r36.CANDIDATES[fid][1];return r36.error(r36.observe(o,key),r36.reference(fid,p)),r36.principles(fid,p,o)
        key=r35.UPGRADES[fid][1];return r35.error(r35.observed(fid,o,key),r35.reference(fid,p,o)),r35.physical(fid,p,o)
    reg=importlib.import_module(f"eda.upgrade{version:03d}.registry")
    if fid in reg.N:return r36.error(reg.observe(o,reg.N[fid][1]),reg.reference(fid,p)),reg.checks(fid,p,o)
    ok=bool(reg.certify(fid,p,o));return (0. if ok else 1.),{"exact":ok}
def candidate(fid: '_EDAAny',version: '_EDAAny',p: '_EDAAny') -> '_EDAAny':
    if version==57:
        from ..upgrade057.array import farfield
        from ..upgrade045.more_reference import certify
        o=clean(farfield(**p));ok=bool(certify(fid,p,o))
        return {"output":o,"grade":100. if ok else 0.,"error":0. if ok else 1.,"physical_checks":{"array_factor":ok},"status":"passed" if ok else "failed"}
    return evaluate(fid,version,p,include_output=True)

def family(job: '_EDAAny') -> 'list[_EDAAny]':
    fid,version=job;rows=[]
    if fid in ALL_FAMILIES:
        try:
            data=native_compare(fid,n=5,upstream=True)
            for idx,r in enumerate(data["rows"]):
                ok=r["passed"];rows.append({"family":fid,"case_index":idx,"parameters":{"bias_grid_index":r["index"],"grid_shape":[5,5]},"input_hash":hash_value([fid,r["index"]]),"grade":r["integration_grade"],"passed":ok,"selected":"native_release" if ok else None,"comparison":{"core":"not_comparable_reduced_model","native":r["integration_grade"],"reference":"repeatability and KCL, same engine"},"output_sha256":hash_value(r["primary_A"])})
        except Exception as exc:
            rows=[{"family":fid,"case_index":i,"passed":False,"error":_eda_handled_error(exc)} for i in range(25)]
        return rows
    for idx,slot in enumerate(SLOTS):
        row={"family":fid,"case_index":idx,"allocation_slot":slot,"selected":None,"passed":False}
        try:
            cfg=configuration(fid,slot);p=cfg["parameters"];require(p is not None,"No configured input")
            row.update({"allocation_id":cfg["id"],"input_hash":hash_value(p),"parameters":p})
            start=time.monotonic();up=candidate(fid,version,p);u_seconds=time.monotonic()-start
            u_ok=up["status"]=="passed" and up["grade"]>=95 and bool(up["physical_checks"]) and all(up["physical_checks"].values())
            uc={"grade":up["grade"],"error":up["error"],"eligible":u_ok,"seconds":u_seconds,"checks":up["physical_checks"]}
            co={"eligible":False,"grade":None};core=None
            try:
                start=time.monotonic()
                # Core must actually accept the same typed parameter contract.
                core=clean(MODELS[fid].run(p))
                err,ch=proof_core(fid,version,p,core);grade=100*max(0.,1-err)
                co={"eligible":grade>=95 and bool(ch) and all(ch.values()),"grade":grade,"error":err,"checks":ch,"seconds":time.monotonic()-start}
            except Exception as exc:co["reason"]=_eda_handled_error(exc)[:180]
            improved=u_ok and (not co["eligible"] or (co["error"]>1e-13 and up["error"]<co["error"]*.5))
            select="upgrade" if improved else "core" if co["eligible"] else None
            row.update({"selected":select,"passed":select is not None,"grade":(uc if select=="upgrade" else co)["grade"] if select else None,"comparison":{"core":co,"upgrade":uc,"common_reference":"family-specific analytical/exact independent proof","material_improvement":improved},"output_sha256":hash_value(up["output"] if select=="upgrade" else core) if select else None})
        except Exception as exc:row["error"]=_eda_handled_error(exc)[:300]
        rows.append(clean(row))
    return rows

def run(dest: '_EDAAny',workers: 'int'=6) -> 'dict[str, _EDAAny]':
    from finalize_upgrade061 import provenance
    root=Path(dest);root.mkdir(parents=True,exist_ok=True);versions=provenance();families=list(all_families());jobs=[(f,versions.get(f)) for f in families]
    results={};start=time.monotonic()
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for i,rows in enumerate(pool.map(family,jobs),1):
            f=rows[0]["family"];results[f]=rows
            if i%25==0:print("Fresh model families",i,flush=True)
            with gzip.open(root/(f+".jsonl.gz"),"wt",compresslevel=3) as out:
                for r in rows:out.write(json.dumps(r,allow_nan=False,separators=(",",":"))+"\n")
    cases=[]
    # Adjacent distinct families in ordered domain registry; each case combines
    # two unique model configurations and gates both. Reuse is by exact hash.
    for i,f in enumerate(families):
        peer=families[(i+1)%len(families)]
        for j in range(25):
            a,b=results[f][j],results[peer][(j+7)%25];ok=a["passed"] and b["passed"]
            cases.append({"client_case_id":f"CC082-{i*25+j+1:05d}","synthetic":True,"mode":"multi_model_independent_stages","primary_family":f,"secondary_family":peer,"primary_index":j,"secondary_index":(j+7)%25,"primary_selection":a.get("selected"),"secondary_selection":b.get("selected"),"primary_output_sha256":a.get("output_sha256"),"secondary_output_sha256":b.get("output_sha256"),"grade":min(a["grade"],b["grade"]) if ok else None,"passed":ok,"physical_coupling":False})
    with gzip.open(root/"client_cases.jsonl.gz","wt",compresslevel=3) as out:
        for r in cases:out.write(json.dumps(r,allow_nan=False,separators=(",",":"))+"\n")
    flat=[r for rows in results.values() for r in rows];accepted=[r for r in flat if r["passed"]]
    summary={"synthetic_cases":len(cases),"families":len(results),"fresh_model_tasks":len(flat),"model_tasks_passed":len(accepted),"multi_model_cases_passed":sum(r["passed"] for r in cases),"minimum_model_grade":min((r["grade"] for r in accepted),default=None),"selection":dict(collections.Counter(r.get("selected") or "blocked" for r in flat)),"failures":[{"family":r["family"],"case_index":r["case_index"],"error":r.get("error"),"comparison":r.get("comparison")} for r in flat if not r["passed"]],"elapsed_s":time.monotonic()-start,"scope":"Synthetic independent-stage multi-model clients; reusable exact result identities; not physical co-simulation or actual customer evidence"}
    (root/"summary.json").write_text(json.dumps(summary,indent=2));return summary
if __name__=="__main__":
    import argparse
    p=argparse.ArgumentParser();p.add_argument("dest");p.add_argument("--workers",type=int,default=6);a=p.parse_args();r=run(a.dest,a.workers);print(json.dumps({k:v for k,v in r.items() if k!="failures"},indent=2))
