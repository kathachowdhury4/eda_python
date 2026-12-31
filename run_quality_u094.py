"""Run the whole-source policy and full unittest regression without hiding failures."""
from pathlib import Path
import os
import subprocess
import sys

def main():
    root=Path(__file__).resolve().parent
    out=root/"reports"/"upgrade094";out.mkdir(parents=True,exist_ok=True)
    env=dict(os.environ,OPENBLAS_NUM_THREADS="1",OMP_NUM_THREADS="1")
    commands=[
        [sys.executable,"-m","eda.quality_gate","--baseline","data/quality_baseline_u094.json","--output",str(out/"quality_audit.json")],
        [sys.executable,"-m","unittest","discover","-s","tests","-p","test_*.py","-v"],
    ]
    result=0
    for command,name in zip(commands,("quality_gate.log","regression.log")):
        with (out/name).open("w",encoding="utf-8") as log:
            completed=subprocess.run(command,cwd=root,env=env,stdout=log,stderr=subprocess.STDOUT)
        if completed.returncode:result=1
    return result

if __name__=="__main__":raise SystemExit(main())
