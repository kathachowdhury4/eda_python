"""Verify curated original profile slots against all accepted family inputs.
No registration or accounting until every accepted row is executed and checked.
"""
import collections,json,math
from campaign017 import OUT,R,prior,read_commit
from eda.original_profiles022 import RECIPES
from eda.family_grid import originals
from eda.module_runtime import expected_binding
from eda.models import MODELS
from eda.catalog import hash_value
from eda.patterns import OUTPUT_PIPELINE
from eda.reference_quality import grade_check,grade_checks

def main():
    rows=[];allowed=collections.defaultdict(list);stats=collections.Counter()
    by=collections.defaultdict(list)
    for r in originals():
        if (r["family_id"],r["profile_id"]) in RECIPES:by[r["family_id"]].append(r)
    for fid,recs in by.items():
        seen,slots=prior(fid)
        for path in sorted((OUT/fid).glob('[0-9]*')):read_commit(path,fid,seen,slots)
        if slots!=set(range(201,10001)):
            print(fid,"extension evidence not complete; deferred");continue
        for r in recs:
            if expected_binding(r)[0]!="unbound_configuration":continue
            f,p,s=r["family_id"],r["profile_id"],r["configuration_slot"];aid=r["model_allocation_id"]
            fn,rtol,atol=RECIPES[(f,p)];m=MODELS[f];stats["attempted"]+=1
            try:
                params,expected=fn(m,s);params=m.parameters(params);h=hash_value(params)
                if h in seen:raise ValueError("duplicate accepted operative inputs")
                actual=OUTPUT_PIPELINE.validate(m.run(params));checks={}
                for k,e in expected.items():
                    a=actual["metrics"][k];ok=math.isclose(a,e,rel_tol=rtol,abs_tol=atol) if type(e) is float and type(a) in (float,int) else a==e
                    checks[k]=grade_check(a,e,ok)
                if not checks or not all(q["passed"] for q in checks.values()):raise ValueError("failed tolerance or 95 grade")
                rows.append({"allocation_id":aid,"family_id":f,"profile_id":p,"slot":s,"input_hash":h,"output_hash":hash_value(actual),"checks":checks,"grade":grade_checks(checks),"passed":True})
                seen.add(h);allowed[(f,p)].append(s);stats["passed"]+=1
            except Exception as e:
                rows.append({"allocation_id":aid,"family_id":f,"profile_id":p,"slot":s,"passed":False,"error":str(e)});stats["failed"]+=1
    (R/"original022_candidate_rows.jsonl").write_text("".join(json.dumps(r,allow_nan=False)+"\n" for r in rows))
    (R/"original022_summary.json").write_text(json.dumps(dict(stats),indent=2))
    (R/"original022_allowed.py").write_text("ALLOWED="+repr({k:tuple(v) for k,v in allowed.items()})+"\n")
    print(dict(stats),dict(allowed))
if __name__=="__main__":main()
