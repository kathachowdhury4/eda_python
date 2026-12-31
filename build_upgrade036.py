import json,csv,hashlib,inspect,sys,math
from pathlib import Path
from eda.upgrade035 import registry as old
from eda.upgrade036 import registry as new,discrete,scaled,geometry
from eda.spec import clean
OUT=Path('reports/upgrade036');OUT.mkdir(exist_ok=True)
def dump(n,o):(OUT/n).write_text(json.dumps(clean(o),indent=2,allow_nan=False))
def main():
    cases=[];admitted={};candidates={}
    for module,collection,idx in [(new,new.CANDIDATES,3),(scaled,scaled.S,2),(discrete,discrete.D,1),(geometry,geometry.G,1)]:
        for fid,entry in collection.items():
            rows=[]
            for scenario,p in [('nominal',None),('stress',entry[idx])]:
                try:r=module.compare(fid,p,include_output=False)
                except Exception as e:r=dict(family_id=fid,selected=None,material_improvement=False,comparison=[dict(option='core',eligible=False,grade=None),dict(option='upgrade',eligible=False,grade=None,failure=type(e).__name__,message=str(e)[:200])])
                r['scenario']=scenario;r['parameter_sha256']=hashlib.sha256(json.dumps(p,sort_keys=True).encode()).hexdigest();rows.append(r);cases.append(r)
            ok=all(r['comparison'][1]['eligible'] for r in rows);improvement=any(r['material_improvement'] for r in rows)
            item=dict(family_id=fid,source=module.__name__,kernel=entry[0].__name__,kernel_sha256=hashlib.sha256(inspect.getsource(entry[0]).encode()).hexdigest(),nominal_and_stress_pass=ok,improved=improvement,minimum_grade=min((r['comparison'][1]['grade'] for r in rows if r['comparison'][1]['grade'] is not None),default=None))
            candidates[fid]=item
            if ok and improvement:admitted[fid]=item
            print(fid,ok,improvement,item['minimum_grade'],flush=True)
    dump('comparisons.json',cases);dump('admissions.json',admitted);dump('candidates.json',candidates)
    rows=old.catalog()
    for r in rows:
        fid=r['family_id']
        if fid in old.UPGRADES:r['candidate_status']='validated_035';r['upgrade_id']=fid+'-U035'
        elif fid in candidates:
            r['candidate_status']='validated_improved_036' if fid in admitted else 'implemented_pending_admission_036';r['upgrade_id']=fid+'-U036';r['method']=candidates[fid]['kernel']
        r['new_admission']=fid in admitted
    dump('family_register.json',rows)
    with (OUT/'family_register.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    stats=dict(total_families=400,prior=24,new_candidates=len(candidates),new_admitted=len(admitted),total_admitted=24+len(admitted),remaining=400-24-len(admitted),blocked_exact=18,comparison_cases=len(cases),candidate_passes=sum(r['comparison'][1]['eligible'] for r in cases),candidate_min_grade=min((r['comparison'][1]['grade'] for r in cases if r['comparison'][1]['eligible']),default=None))
    dump('summary.json',stats);print(json.dumps(stats,indent=2))
if __name__=='__main__':main()
