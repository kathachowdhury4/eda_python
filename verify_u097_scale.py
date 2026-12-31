"""Continuum manufactured variable-coefficient convergence and scale."""
from __future__ import annotations
from pathlib import Path
from typing import Any
import numpy as np
from eda.artifacts import atomic_json
from eda.upgrade097.field import solve

def continuum(n: int) -> dict[str,Any]:
    x=np.arange(1,n+1)/(n+1)
    s=np.sin(np.pi*x)
    u=s[:,None,None]*s[None,:,None]*s[None,None,:]
    k=np.broadcast_to(1+x[:,None,None],u.shape).copy()
    forcing=3*np.pi**2*k*u-np.pi*np.cos(np.pi*x)[:,None,None]*s[None,:,None]*s[None,None,:]
    result=solve([n]*3,k,forcing,memory_budget_mb=800,tolerance=1e-9,return_field=True)
    numerical=np.array(result.pop("field"))
    error=float(np.linalg.norm(numerical-u)/np.linalg.norm(u))
    return {**result,"continuum_relative_error":error,"n":n,
            "passed":result["status"]=="PASS" and error<.003,
            "reference":"u=sin(pi*x)sin(pi*y)sin(pi*z), k=1+x; f=-div(k grad u)"}

def main() -> int:
    rows=[continuum(n) for n in (32,64,160)]
    rate=float(np.log(rows[0]["continuum_relative_error"]/rows[1]["continuum_relative_error"])/np.log(65/33))
    report={"runs":rows,"observed_order_32_to_64":rate,
            "passed":all(row["passed"] for row in rows) and rate>1.3,
            "scope":"Variable-coefficient CPU PDE, spatial DOFs; not distinct catalogue models or GPU"}
    atomic_json(Path("reports/upgrade097/variable_scale.json"),report,indent=2)
    return int(not report["passed"])

if __name__=="__main__":
    raise SystemExit(main())
