"""18 reduced compact-family nonlinear MNA transient checks against DC roots."""
from __future__ import annotations
from pathlib import Path
from typing import Any
from scipy.optimize import brentq
from eda.artifacts import atomic_json
from eda.compact_research import MODELS
from eda.upgrade056.device import evaluate
from eda.upgrade097.circuit import adaptive

def sample(fid: str) -> dict[str,Any]:
    p=MODELS[fid].params(None)
    gk,dk=("vbe","vce") if "vbe" in p else ("vgs","vds")
    g,v=p[gk],p[dk];gp=g+.001
    current=evaluate(fid,p,0.)["metrics"]["output_current_a"]
    resistance=100.;supply=v+resistance*current
    def residual(d: float) -> float:
        i=evaluate(fid,{**p,gk:gp,dk:d},0.)["metrics"]["output_current_a"]
        return (supply-d)/resistance-i
    expected=brentq(residual,v-.025,v+.025,xtol=1e-13)
    spec={"elements":[
      {"name":"Vg","kind":"V","a":"g","b":"0","value":g,"waveform":[[0.,g],[1e-8,gp],[1e-6,gp]]},
      {"name":"Vs","kind":"V","a":"s","b":"0","value":supply},
      {"name":"R","kind":"R","a":"s","b":"d","value":resistance},
      {"name":"C","kind":"C","a":"d","b":"0","value":1e-12}],
      "devices":[{"name":"M","family_id":fid,"terminals":["g","d","0"],"parameters":{}}]}
    result=adaptive(spec,1e-6,1e-9,rtol=1e-4)
    got=result["rows"][-1]["node_voltages_v"]["d"];error=abs(got-expected)
    return {"family":fid,"passed":error<1e-5,"expected_dc_v":expected,"transient_final_v":got,
            "error_v":error,"accepted_steps":result["accepted"],"rejected_steps":result["rejected"]}

def main() -> int:
    rows=[]
    for fid in MODELS:
        try:
            rows.append(sample(fid))
        except Exception as exc:
            rows.append({"family":fid,"passed":False,"error_type":type(exc).__name__})
    report={"cases":rows,"passed":sum(r["passed"] for r in rows),"total":len(rows),
            "scope":"Same reduced compact law evaluated by independent scalar DC root vs nonlinear transient settling; not foundry models or 180,000 configurations"}
    atomic_json(Path("reports/upgrade097/nonlinear_families.json"),report,indent=2)
    return int(report["passed"]!=report["total"])

if __name__=="__main__":
    raise SystemExit(main())
