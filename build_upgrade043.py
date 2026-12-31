import csv,hashlib,inspect,json
from pathlib import Path
from eda.upgrade043 import registry as r
from eda.upgrade043.unified import catalog
from eda.upgrade040 import unified as previous
from eda.upgrade039 import unified as preprevious2
from eda.upgrade038 import unified as preprevious
from eda.upgrade037 import unified as prior
from eda.upgrade036 import unified as earlier
from eda.upgrade035.registry import UPGRADES
OUT=Path('reports/upgrade043');OUT.mkdir(exist_ok=True)
def dump(name,obj):(OUT/name).write_text(json.dumps(obj,indent=2,allow_nan=False))
def main():
    cases=[];admitted={};candidates={}
    from eda.upgrade042.unified import cumulative_admissions
    before=cumulative_admissions()|set(preprevious2.admissions())|set(preprevious.admissions())|set(prior.admissions())|set(earlier.admissions())|set(UPGRADES);cs={**r.N,**r.D}
    assert not set(cs)&before,'duplicated already admitted family'
    for fid,v in cs.items():
        rows=[]
        for scenario,p in [('nominal',None),('stress',v[2] if fid in r.N else v[1])]:
            try:x=r.compare(fid,p,include_output=False)
            except Exception as e:x=dict(family_id=fid,comparison=[dict(eligible=False,grade=None),dict(eligible=False,grade=None,message=str(e))],material_improvement=False)
            x['scenario']=scenario;rows.append(x);cases.append(x)
        good=all(x['comparison'][1]['eligible'] for x in rows);better=any(x['material_improvement'] for x in rows)
        z=dict(family_id=fid,kernel=v[0].__name__,kernel_sha256=hashlib.sha256(inspect.getsource(v[0]).encode()).hexdigest(),nominal_and_stress_pass=good,improved=better)
        candidates[fid]=z
        if good and better:admitted[fid]=z
        print(fid,good,better,[x['comparison'][1].get('grade') for x in rows],flush=True)
    dump('comparisons.json',cases);dump('candidates.json',candidates);dump('admissions.json',admitted)
    rows=catalog();dump('family_register.json',rows)
    keys=list(dict.fromkeys(k for row in rows for k in row))
    with (OUT/'family_register.csv').open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(rows)
    stats=dict(total_families=len(rows),prior_admitted=len(before),new_candidates=len(candidates),new_admitted=len(admitted),total_admitted=len(before|set(admitted)),remaining=400-len(before|set(admitted)),comparison_cases=len(cases),candidate_passes=sum(x['comparison'][1]['eligible'] for x in cases),minimum_grade=min((x['comparison'][1]['grade'] for x in cases if x['comparison'][1]['eligible']),default=None))
    dump('summary.json',stats);print(stats,flush=True)
if __name__=='__main__':main()
