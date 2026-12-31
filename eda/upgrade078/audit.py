"""Recompute all recorded scoped grades, evidence hashes and coverage."""
from typing import Any as _EDAAny
import argparse,gzip,hashlib,json,math
from pathlib import Path
import numpy as np
from .catalog import DEVICES,UNAVAILABLE,LIBRARY_SHA256

def require(test: '_EDAAny', message: '_EDAAny') -> None:
    if not test:raise ValueError(message)

def load(path: '_EDAAny') -> '_EDAAny':return json.loads(path.read_text())

def audit(root: '_EDAAny') -> 'dict[str, _EDAAny]':
    root=Path(root);dc=load(root/"final_dc_campaign"/"summary.json");dy=load(root/"dynamic_campaign"/"summary.json")
    require({x["family"] for x in dc["family_results"]}==set(DEVICES)|set(UNAVAILABLE),"Family coverage")
    require(dc["industry_qualified"]==dy["industry_qualified"]==0,"Qualification boundary")
    total=0;minimum=100.;dyn_total=0;dyn_min=100.;cases=0
    for f in dc["family_results"]:
        fid=f["family"]
        require(f["industry_qualified"] is False,"Industry classification")
        if fid in UNAVAILABLE:
            require(f["status"]=="blocked_missing_exact_backend" and f["tested"]==0,"Unavailable family classification");continue
        require(f["native_sha256"]==LIBRARY_SHA256 and f["independent_reference"] is False,"Native provenance")
        file=root/"final_dc_campaign"/(fid+".jsonl.gz")
        require(hashlib.sha256(file.read_bytes()).hexdigest()==f["evidence_sha256"],"DC evidence integrity")
        seen=set();n=f["tested"];width=math.isqrt(n);min_f=100.
        with gzip.open(file,"rt") as stream:
            for line in stream:
                r=json.loads(line);i,j=r["index"];key=(i,j)
                require(key not in seen and 0<=i<width and 0<=j<width,"Sweep identity")
                seen.add(key);u,v=r["primary_A"],r["alternate_A"]
                require(set(u)==set(v)==({"g","d","s","b"} if DEVICES[fid].fourth else {"g","d","s"}),"Terminal coverage")
                errors={t:abs(u[t]-v[t])/(1e-9+1e-4*max(abs(u[t]),abs(v[t]))) for t in u}
                kcl=max(abs(sum(z.values()))/(1e-10+1e-6*sum(abs(w) for w in z.values())) for z in (u,v))
                grade=max(0.,100-5*max(kcl,*errors.values()))
                require(math.isclose(grade,r["integration_grade"],abs_tol=1e-12) and grade>=95 and r["passed"] is True,"DC score mismatch")
                min_f=min(min_f,grade)
        require(len(seen)==width*width==n==f["passed"] and math.isclose(min_f,f["minimum_integration_grade"],abs_tol=1e-12),"DC coverage/summary")
        total+=n;minimum=min(minimum,min_f)
    require({x["family"] for x in dy["families"]}==set(DEVICES),"Dynamic family coverage")
    for f in dy["families"]:
        path=root/"dynamic_campaign"/(f["family"]+".json")
        require(hashlib.sha256(path.read_bytes()).hexdigest()==f["file_sha256"],"Dynamic evidence integrity")
        r=load(path);require(r["family"]==f["family"] and r["industry_qualified"] is False,"Dynamic identity")
        require({(x["analysis"],x["excitation"]) for x in r["cases"]}=={(a,e) for a in ("ac","transient") for e in ("g","d")} and len(r["cases"])==4,"Dynamic case coverage")
        for c in r["cases"]:
            if c["analysis"]=="ac":
                u=np.asarray(c["native_real_A_per_V"])+1j*np.asarray(c["native_imag_A_per_V"]);v=np.asarray(c["alternate_real_A_per_V"])+1j*np.asarray(c["alternate_imag_A_per_V"])
                ratio=np.max(np.abs(u-v)/(1e-9+1e-4*np.maximum(np.abs(u),np.abs(v))),axis=0)
                kcl=np.maximum(*[np.abs(z.sum(axis=0))/(1e-10+1e-6*np.abs(z).sum(axis=0)) for z in (u,v)])
                derivative=np.asarray(c["dc_derivative_A_per_V"])
                extra=float(np.max(np.abs(u[:,0].real-derivative)/(1e-7+0.005*np.maximum(np.abs(u[:,0].real),np.abs(derivative)))))
            else:
                u=np.asarray(c["native_A"]);v=np.asarray(c["refined_A"])
                ratio=np.max(np.abs(u-v)/(1e-7+0.02*np.maximum(np.abs(u),np.abs(v))),axis=0)
                kcl=np.maximum(*[np.abs(z.sum(axis=0))/(1e-9+1e-5*np.abs(z).sum(axis=0)) for z in (u,v)])
                extra=0.
            ratios=np.maximum(ratio,kcl);grade=max(0.,100-5*max(float(np.max(ratios)),extra))
            require(np.allclose(ratios,c["point_error_ratios"],rtol=1e-12,atol=1e-12) and grade>=95 and math.isclose(grade,c["grade"],abs_tol=1e-10),"Dynamic score mismatch")
            require(len(ratios)==c["points"]==c["passed_points"] and c["passed"] is True,"Dynamic coverage")
            cases+=1;dyn_total+=len(ratios);dyn_min=min(dyn_min,grade)
    require(total==dc["native_dc_tested"]==dc["native_dc_passed"] and dyn_total==dy["points"]==dy["passed_points"] and cases==dy["cases"]==dy["passed_cases"],"Totals")
    return {"dc_verified":total,"dc_min_grade":minimum,"dynamic_points_verified":dyn_total,"dynamic_cases_verified":cases,"dynamic_min_grade":dyn_min,"exact_industry_qualified":0}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root");a=p.parse_args();print(json.dumps(audit(a.root),indent=2))
