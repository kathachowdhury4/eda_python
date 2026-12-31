"""Public bounded native device selector and repeatability/conservation qualification."""
from typing import Any as _EDAAny
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path
from .catalog import DEVICES, UNAVAILABLE
from ..upgrade079.catalog import ALL_FAMILIES,device

def solve(family: '_EDAAny', *, n: 'int'=100, reverse: 'bool'=False, point: '_EDAAny'=None, timeout: 'int'=90, analysis: 'str'="dc", excitation: 'str'="g", temperature: 'float'=27., upstream: 'bool'=False) -> '_EDAAny':
    if family not in (ALL_FAMILIES if upstream else DEVICES):raise ValueError(UNAVAILABLE.get(family,"Unknown family"))
    if type(n) is not int or not 2<=n<=100:raise ValueError("n must be 2..100")
    if type(reverse) is not bool:raise ValueError("reverse must be boolean")
    root=Path(__file__).resolve().parents[2]
    if analysis not in ("dc","ac","tran") or excitation not in ("g","d"):raise ValueError("Analysis/excitation")
    if point is not None and (not isinstance(point,(tuple,list)) or len(point)!=2 or any(type(x) not in (float,int) or not math.isfinite(x) for x in point) or not device(family).gate_range[0]<=point[0]<=device(family).gate_range[1] or not device(family).drain_range[0]<=point[1]<=device(family).drain_range[1]):raise ValueError("Bias outside explicit benchmark envelope")
    request={"family":family,"n":n,"reverse":reverse,"point":point,"analysis":analysis,"excitation":excitation,"temperature":temperature}
    env={**os.environ,"OPENBLAS_NUM_THREADS":"1","OMP_NUM_THREADS":"1"}
    with tempfile.TemporaryDirectory(prefix="eda-native-") as sandbox:
        env.update({"PYTHONPATH":str(root),"HOME":sandbox,"SPICE_SCRIPTS":sandbox})
        p=subprocess.run([sys.executable,"-m","eda.upgrade078.worker"],input=json.dumps(request),text=True,capture_output=True,cwd=sandbox,env=env,timeout=timeout)
    if p.returncode:raise RuntimeError(f"Native isolated worker failed ({p.returncode}): {p.stderr[-1200:]}")
    output=json.loads(p.stdout)
    if output["family"]!=family:raise RuntimeError("Native identity mismatch")
    return output

def _index(result: '_EDAAny', dev: '_EDAAny', n: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    values=result["voltages"]
    def nearest(value: '_EDAAny',bounds: '_EDAAny') -> '_EDAAny':
        k=round((value-bounds[0])*(n-1)/(bounds[1]-bounds[0]))
        target=bounds[0]+k*(bounds[1]-bounds[0])/(n-1)
        if not 0<=k<n or abs(value-target)>1e-8:raise ValueError("Sweep coordinate mismatch")
        return k
    rows={}
    for i,(g,d) in enumerate(zip(values["g"],values["d"])):
        key=(nearest(g,dev.gate_range),nearest(d,dev.drain_range))
        if key in rows:raise ValueError("Duplicate sweep location")
        rows[key]={t:v[i] for t,v in result["currents"].items()}
    if len(rows)!=n*n:raise ValueError("Incomplete sweep")
    return rows

def compare(family: '_EDAAny',n: 'int'=100,temperature: 'float'=27.,upstream: 'bool'=False) -> 'dict[str, _EDAAny]':
    dev=device(family)
    a=solve(family,n=n,temperature=temperature,upstream=upstream);b=solve(family,n=n,reverse=True,temperature=temperature,upstream=upstream)
    x,y=_index(a,dev,n),_index(b,dev,n)
    if a["native_sha256"]!=b["native_sha256"]:raise RuntimeError("Engine changed")
    rows=[]
    for i,j in sorted(x):
        u,v=x[i,j],y[i,j]
        # Mixed absolute/relative tolerance; both terminals and KCL must satisfy it.
        errors={t:abs(u[t]-v[t])/(1e-9+1e-4*max(abs(u[t]),abs(v[t]))) for t in u}
        kcl=max(abs(sum(z.values()))/(1e-10+1e-6*sum(abs(w) for w in z.values())) for z in (u,v))
        ratio=max(kcl,*errors.values());grade=max(0.,100-5*ratio)
        rows.append({"index":[i,j],"primary_A":u,"alternate_A":v,"terminal_error_ratio":errors,"kcl_error_ratio":kcl,"integration_grade":grade,"passed":ratio<=1})
    return {"family":family,"name":dev.name,"release":dev.release,"engine":a["native_version"],"native_sha256":a["native_sha256"],"osdi_sha256":a.get("osdi_sha256"),"temperature_C":temperature,"deck_sha256":[a["deck_sha256"],b["deck_sha256"]],"diagnostics":sorted(set(a["diagnostics"]+b["diagnostics"])),"minimum_integration_grade":min(r["integration_grade"] for r in rows),"passed":sum(r["passed"] for r in rows),"tested":len(rows),"independent_reference":False,"industry_qualified":False,"rows":rows}
