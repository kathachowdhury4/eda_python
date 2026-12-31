"""Run U096 structural, numerical and complete integrated regression evidence."""
from __future__ import annotations
import os
from pathlib import Path
import subprocess
import sys

def main() -> int:
    root=Path(__file__).resolve().parent
    out=root/"reports"/"upgrade096"
    out.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    tasks=[
        ("quality_gate.log",[sys.executable,"-m","eda.quality_gate095","--baseline","data/quality_baseline_u095.json","--output",str(out/"quality_audit.json")]),
        ("qualification.log",[sys.executable,"-m","eda.upgrade096","qualify","--output",str(out/"qualification.json")]),
        ("regression.log",[sys.executable,"-m","unittest","discover","-s","tests","-p","test_*.py","-v"]),
    ]
    successes=[]
    for log,args in tasks:
        with (out/log).open("w",encoding="utf-8") as f:
            successes.append(subprocess.run(args,cwd=root,env=env,stdout=f,stderr=subprocess.STDOUT,check=False).returncode==0)
    return int(not all(successes))

if __name__=="__main__":
    raise SystemExit(main())
