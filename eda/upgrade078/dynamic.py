"""AC complex-port and transient convergence checks on native models."""
from typing import Any as _EDAAny
from eda.architecture import handled_error as _eda_handled_error
import argparse
from concurrent.futures import ThreadPoolExecutor
import hashlib
import json
from pathlib import Path
import numpy as np
from .catalog import DEVICES
from .native import solve

def _complex(v: '_EDAAny') -> '_EDAAny':
    a=np.asarray(v)
    return a[:,0]+1j*a[:,1] if a.ndim==2 else a.astype(complex)

def assess_ac(family: '_EDAAny', point: '_EDAAny', excitation: '_EDAAny', *, upstream: 'bool'=False, temperature: 'float'=27.) -> 'dict[str, _EDAAny]':
    a=solve(family,n=100,point=point,analysis="ac",excitation=excitation,upstream=upstream,temperature=temperature)
    b=solve(family,n=100,point=point,analysis="ac",excitation=excitation,reverse=True,upstream=upstream,temperature=temperature)
    f=_complex(a["scale"]).real
    if not np.allclose(f,np.linspace(1,1e9,100),rtol=1e-10,atol=1e-5) or not np.array_equal(f,_complex(b["scale"]).real):raise ValueError("AC axis mismatch")
    t=list(a["currents"]);u=np.array([_complex(a["currents"][k]) for k in t]);v=np.array([_complex(b["currents"][k]) for k in t])
    r=np.max(np.abs(u-v)/(1e-9+1e-4*np.maximum(np.abs(u),np.abs(v))),axis=0)
    k=np.maximum(*[np.abs(np.sum(z,axis=0))/(1e-10+1e-6*np.sum(np.abs(z),axis=0)) for z in (u,v)])
    ratios=np.maximum(r,k)
    # Centered DC derivatives independently calculated using two additional OP runs.
    axis=0 if excitation=="g" else 1
    h=1e-5
    lo=list(point);hi=list(point);lo[axis]-=h;hi[axis]+=h
    low=solve(family,point=lo,upstream=upstream,temperature=temperature);high=solve(family,point=hi,upstream=upstream,temperature=temperature)
    derivative=np.array([(high["currents"][key][0]-low["currents"][key][0])/(2*h) for key in t])
    deriv_ratio=np.max(np.abs(u[:,0].real-derivative)/(1e-7+0.005*np.maximum(np.abs(u[:,0].real),np.abs(derivative))))
    ratio=max(float(np.max(ratios)),float(deriv_ratio))
    return {"analysis":"ac","excitation":excitation,"terminals":t,"frequency_Hz":f.tolist(),"native_real_A_per_V":u.real.tolist(),"native_imag_A_per_V":u.imag.tolist(),"alternate_real_A_per_V":v.real.tolist(),"alternate_imag_A_per_V":v.imag.tolist(),"dc_derivative_A_per_V":derivative.tolist(),"dc_derivative_error_ratio":float(deriv_ratio),"point_error_ratios":ratios.tolist(),"points":len(f),"passed_points":int(np.sum(ratios<=1)),"grade":max(0.,100.-5*ratio),"passed":ratio<=1,
            "deck_sha256":[a["deck_sha256"],b["deck_sha256"],low["deck_sha256"],high["deck_sha256"]]}

def assess_transient(family: '_EDAAny',point: '_EDAAny',excitation: '_EDAAny', *, upstream: 'bool'=False, temperature: 'float'=27.) -> 'dict[str, _EDAAny]':
    a=solve(family,point=point,analysis="tran",excitation=excitation,upstream=upstream,temperature=temperature)
    b=solve(family,point=point,analysis="tran",excitation=excitation,reverse=True,upstream=upstream,temperature=temperature)
    ta=np.asarray(a["scale"]);tb=np.asarray(b["scale"])
    end=100e-6 if family=="D03-F24" else 15e-9
    start=max(ta[0],tb[0]) if family=="D03-F24" else 0.
    if any(np.any(np.diff(t)<=0) or t[0]>end*1e-3 or t[-1]<end*(1-1e-5) for t in (ta,tb)):raise ValueError("Invalid transient time scale")
    t=list(a["currents"]);grid=np.linspace(start,end,301)
    u=np.array([np.interp(grid,ta,a["currents"][key]) for key in t]);v=np.array([np.interp(grid,tb,b["currents"][key]) for key in t])
    # Tolerance includes interpolation and the two transient integration step limits.
    r=np.max(np.abs(u-v)/(1e-7+0.02*np.maximum(np.abs(u),np.abs(v))),axis=0)
    k=np.maximum(*[np.abs(np.sum(z,axis=0))/(1e-9+1e-5*np.sum(np.abs(z),axis=0)) for z in (u,v)])
    ratios=np.maximum(r,k);ratio=float(np.max(ratios))
    return {"analysis":"transient","excitation":excitation,"terminals":t,"time_s":grid.tolist(),"native_A":u.tolist(),"refined_A":v.tolist(),"raw_step_counts":[len(ta),len(tb)],"point_error_ratios":ratios.tolist(),"points":len(grid),"passed_points":int(np.sum(ratios<=1)),"grade":max(0.,100.-5*ratio),"passed":ratio<=1,"deck_sha256":[a["deck_sha256"],b["deck_sha256"]]}

def family_run(family: '_EDAAny') -> 'dict[str, _EDAAny]':
    d=DEVICES[family]
    point=[sum(d.gate_range)/2,sum(d.drain_range)/2]
    result={"family":family,"bias_V":point,"cases":[],"industry_qualified":False}
    for name,fn in (("ac",assess_ac),("transient",assess_transient)):
        for e in ("g","d"):
            try:result["cases"].append(fn(family,point,e))
            except Exception as exc:result["cases"].append({"analysis":name,"excitation":e,"passed":False,"error":_eda_handled_error(exc),"points":0,"passed_points":0,"grade":0.})
    return result

def campaign(folder: '_EDAAny') -> 'dict[str, _EDAAny]':
    folder=Path(folder);folder.mkdir(parents=True,exist_ok=False)
    summaries=[]
    with ThreadPoolExecutor(max_workers=4) as pool:
        for result in pool.map(family_run,DEVICES):
            file=folder/(result["family"]+".json")
            file.write_text(json.dumps(result,allow_nan=False,separators=(",",":")))
            summary={"family":result["family"],"file_sha256":hashlib.sha256(file.read_bytes()).hexdigest(),"cases":[{k:v for k,v in c.items() if k in ("analysis","excitation","passed","error","grade","points","passed_points","dc_derivative_error_ratio")} for c in result["cases"]]}
            summaries.append(summary);print(json.dumps(summary),flush=True)
    cases=[c for s in summaries for c in s["cases"]]
    report={"families":summaries,"cases":len(cases),"passed_cases":sum(c["passed"] for c in cases),"points":sum(c["points"] for c in cases),"passed_points":sum(c["passed_points"] for c in cases),"industry_qualified":0,"scope":"Same-engine AC topology, low-frequency DC derivative, transient step refinement, and KCL, not independent foundry validation"}
    (folder/"summary.json").write_text(json.dumps(report,indent=2));return report

if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("output");a=p.parse_args();r=campaign(a.output);print({k:v for k,v in r.items() if k!="families"});raise SystemExit(r["passed_cases"]!=r["cases"])
