import argparse,json
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
from eda.upgrade084.external import compare
def run(dest,campaign):
    dest=Path(dest);dest.mkdir(parents=True,exist_ok=False)
    jobs=[(f,t) for f in ("D03-F04","D03-F09","D03-F10","D03-F11","D03-F12") for t in (-40.,125.)] if campaign=="corners" else [(f,27.) for f in ("D03-F07","D03-F13","D03-F14","D03-F18","D03-F24")]
    if campaign=="builtin":jobs=[(f,27.) for f in ("D03-F05","D03-F06","D03-F14","D03-F18")]
    def task(pair):
        f,t=pair
        try:return compare(dest/(f+"_"+str(t)),f,t,use_builtin=campaign=="builtin")
        except Exception as e:return {"family":f,"temperature_C":t,"error":str(e),"tested":0,"passed":0}
    with ThreadPoolExecutor(max_workers=3) as pool:
        rows=list(pool.map(task,jobs))
    r={"attempted_expected":sum(10000 if t==27. else 625 for _,t in jobs),"tested":sum(x["tested"] for x in rows),"passed":sum(x["passed"] for x in rows),"minimum_grade":min((x["minimum_grade"] for x in rows if "minimum_grade" in x),default=None),"rows":rows}
    (dest/"summary.json").write_text(json.dumps(r,indent=2));return r
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("campaign",choices=["corners","adms","builtin"]);p.add_argument("output");a=p.parse_args();print(json.dumps(run(a.output,a.campaign),indent=2))
