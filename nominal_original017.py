"""Create new near-nominal P01 standard-fixture bindings from analytic CASES.

Only families whose full extension-evidence stream is already available in
checkpoint 013 are eligible: no collision with its 9,800 accepted profiles
or any original reference may be counted. Unverified candidates never enter
the module runtime.
"""
import collections,json,math,pathlib
from resume_grid015 import META,load_prior,R
from eda.campaign import CASES
from eda.family_grid import all_families,configuration,allocation_id
from eda.models import MODELS
from eda.catalog import hash_value
from eda.patterns import OUTPUT_PIPELINE

def near_nominal(fid,slot):
    if not 2<=slot<=20:raise ValueError('only P01 slots 2–20')
    key,metric,oracle,rtol,atol=CASES[fid];m=MODELS[fid];nom=m.defaults[key]
    if type(nom) is not float or not math.isfinite(nom) or nom<=0:raise ValueError('positive nominal scalar required')
    # Small deterministic perturbation of a real physical/control parameter;
    # deliberately distinct from the 1% sampling increments of other profiles.
    p=m.parameters({key:nom*(1+(slot-11.5)*0.000371)})
    e=float(oracle(p))
    if not math.isfinite(e):raise ValueError('nonfinite reference')
    return p,{metric:e},rtol,atol

def run(max_families):
    candidates=[f for f in all_families() if f in CASES and f in META and META[f][1]['untested']==0]
    rows=[];bindings={};attempts=collections.Counter()
    for fid in candidates[:max_families]:
        seen,slots=load_prior(fid)
        # Exact full family evidence only: no assumptions about completed slots.
        if len(slots)!=9800:continue
        for slot in range(2,21):
            cfg=configuration(fid,slot);aid=allocation_id(fid,slot)
            if cfg['status']!='unbound_configuration':continue
            attempts['checked']+=1
            try:
                p,e,rtol,atol=near_nominal(fid,slot);h=hash_value(p)
                if h in seen:raise ValueError('duplicate input')
                out=OUTPUT_PIPELINE.validate(MODELS[fid].run(p));checks={}
                for k,v in e.items():
                    a=out['metrics'][k];grade=max(0.,100*(1-abs(a-v)/abs(v))) if v else None
                    ok=type(a) in (float,int) and math.isfinite(a) and math.isclose(a,v,rel_tol=rtol,abs_tol=atol) and (grade is None or grade>=80)
                    checks[k]={'actual':a,'expected':v,'grade':grade,'passed':ok}
                if not all(q['passed'] for q in checks.values()):raise ValueError('reference check failed')
                grade=min((q['grade'] for q in checks.values() if q['grade'] is not None),default=None)
                v={'allocation_id':aid,'family_id':fid,'slot':slot,'profile_id':'P01','input_hash':h,'output_hash':hash_value(out),'checks':checks,'grade':grade,'passed':True}
                bindings[aid]={'family_id':fid,'parameters':p,'expected':e,'rtol':rtol,'atol':atol,'input_hash':h}
                seen.add(h);attempts['passed']+=1;rows.append(v)
            except Exception as exc:
                attempts['failed']+=1;rows.append({'allocation_id':aid,'family_id':fid,'slot':slot,'passed':False,'error':f'{type(exc).__name__}: {str(exc)[:200]}'})
    (R/'nominal017_candidates.json').write_text(json.dumps(bindings,separators=(',',':')))
    (R/'nominal017_evidence.jsonl').write_text(''.join(json.dumps(x,separators=(',',':'),allow_nan=False)+'\n' for x in rows))
    (R/'nominal017_summary.json').write_text(json.dumps(dict(attempts),indent=2))
    print(dict(attempts),flush=True)
if __name__=='__main__':
    import sys
    run(int(sys.argv[1]))
