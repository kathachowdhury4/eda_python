"""Audit campaign identity, evidence bytes, completeness and score arithmetic."""
from typing import Any as _EDAAny
import argparse,gzip,hashlib,json,math
from pathlib import Path
import numpy as np
from .catalog import ALL_FAMILIES,OSDI_MODELS,device,artifact
from ..upgrade078.catalog import LIBRARY_SHA256

def need(ok: '_EDAAny',reason: '_EDAAny') -> None:
    if not ok:raise ValueError(reason)
def read(path: '_EDAAny') -> '_EDAAny':return json.loads(path.read_text())
def sha(path: '_EDAAny') -> '_EDAAny':return hashlib.sha256(path.read_bytes()).hexdigest()

def audit_dc(root: '_EDAAny',temps: '_EDAAny',n: '_EDAAny') -> 'dict[str, _EDAAny]':
    s=read(root/"summary.json");total=0;minimum=100.;seen_tasks=set()
    for f in s["rows"]:
        fid,t=f["family"],f["temperature_C"]
        need(fid in ALL_FAMILIES and t in temps and (fid,t) not in seen_tasks,"DC task identity")
        seen_tasks.add((fid,t));dev=device(fid)
        need(f["status"]=="pass" and f["tested"]==f["passed"]==n*n and f["industry_qualified"] is False,"DC result scope")
        need(f["native_sha256"]==LIBRARY_SHA256 and f["release"]==dev.release and f["osdi_sha256"]==(OSDI_MODELS[fid].sha256 if fid in OSDI_MODELS else None),"Model identity")
        path=root/f["evidence"];need(sha(path)==f["sha256"],"DC evidence hash")
        seen=set();fg=100.
        with gzip.open(path,"rt") as stream:
            for line in stream:
                r=json.loads(line);idx=tuple(r["index"]);u,v=r["primary_A"],r["alternate_A"]
                need(len(idx)==2 and idx not in seen and all(type(i) is int and 0<=i<n for i in idx),"DC index")
                seen.add(idx);need(set(u)==set(v)==({"g","d","s","b"} if dev.fourth else {"g","d","s"}),"Terminal coverage")
                e=max(abs(u[k]-v[k])/(1e-9+1e-4*max(abs(u[k]),abs(v[k]))) for k in u)
                kcl=max(abs(sum(z.values()))/(1e-10+1e-6*sum(abs(w) for w in z.values())) for z in (u,v))
                grade=max(0.,100-5*max(e,kcl))
                need(grade>=95 and r["passed"] is True and math.isclose(grade,r["integration_grade"],abs_tol=1e-12),"DC grade")
                fg=min(fg,grade)
        need(len(seen)==n*n and math.isclose(fg,f["minimum_integration_grade"],abs_tol=1e-12),"DC result count/grade")
        minimum=min(minimum,fg);total+=len(seen)
    need(seen_tasks=={(f,t) for f in ALL_FAMILIES for t in temps} and total==s["tested"]==s["passed"],"DC aggregate")
    return {"points_verified":total,"minimum_grade":minimum,"families":len(ALL_FAMILIES)}

def audit_dynamic(root: '_EDAAny') -> 'dict[str, _EDAAny]':
    s=read(root/"summary.json");seen=set();points=0;cases=0;minimum=100.
    for f in s["rows"]:
        fid=f["family"];need(fid not in seen and fid in ALL_FAMILIES,"Dynamic family identity");seen.add(fid)
        path=root/f["evidence"];need(sha(path)==f["sha256"],"Dynamic evidence hash");r=read(path)
        need(r["family"]==fid and r["temperature_C"]==27.,"Dynamic identity")
        need(len(r["cases"])==4 and {(x["analysis"],x["excitation"]) for x in r["cases"]}=={(a,b) for a in ("ac","transient") for b in ("g","d")},"Dynamic coverage")
        for c in r["cases"]:
            if c["analysis"]=="ac":
                u=np.asarray(c["native_real_A_per_V"])+1j*np.asarray(c["native_imag_A_per_V"])
                v=np.asarray(c["alternate_real_A_per_V"])+1j*np.asarray(c["alternate_imag_A_per_V"])
                ratio=np.max(np.abs(u-v)/(1e-9+1e-4*np.maximum(np.abs(u),np.abs(v))),axis=0)
                kcl=np.maximum(*[np.abs(z.sum(axis=0))/(1e-10+1e-6*np.abs(z).sum(axis=0)) for z in (u,v)])
                d=np.asarray(c["dc_derivative_A_per_V"]);extra=float(np.max(np.abs(u[:,0].real-d)/(1e-7+.005*np.maximum(np.abs(u[:,0].real),np.abs(d)))))
            else:
                u=np.asarray(c["native_A"]);v=np.asarray(c["refined_A"])
                ratio=np.max(np.abs(u-v)/(1e-7+.02*np.maximum(np.abs(u),np.abs(v))),axis=0)
                kcl=np.maximum(*[np.abs(z.sum(axis=0))/(1e-9+1e-5*np.abs(z).sum(axis=0)) for z in (u,v)])
                extra=0.
            ratios=np.maximum(ratio,kcl);grade=max(0.,100-5*max(float(np.max(ratios)),extra))
            need(grade>=95 and math.isclose(grade,c["grade"],abs_tol=1e-10) and c["passed"] and np.allclose(ratios,c["point_error_ratios"],rtol=1e-12,atol=1e-12),"Dynamic grade")
            need(len(ratios)==c["points"]==c["passed_points"],"Dynamic points")
            points+=len(ratios);cases+=1;minimum=min(minimum,grade)
    need(seen==ALL_FAMILIES and cases==s["cases"]==s["passed_cases"] and points==s["points"]==s["passed_points"],"Dynamic aggregate")
    return {"points_verified":points,"cases_verified":cases,"minimum_grade":minimum}

def audit(root: '_EDAAny') -> 'dict[str, _EDAAny]':
    root=Path(root)
    for f in OSDI_MODELS:artifact(f)
    return {"nominal_dc":audit_dc(root/"dc180k",[27.],100),"temperature_dc":audit_dc(root/"final_temperature_corners",[-40.,125.],25),"dynamic":audit_dynamic(root/"final_dynamic"),"independent_reference_qualified":0,"foundry_signoff":0}

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("root");a=p.parse_args();print(json.dumps(audit(a.root),indent=2))
