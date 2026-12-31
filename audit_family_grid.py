"""Reconcile immutable original evidence and every expansion wave.

No double counting of pilot cases, duplicate remediations or diode reruns.
Output source-to-result manifest and family-level validation dispositions.
"""
import collections,csv,gzip,hashlib,json,pathlib,math,logging
from eda.family_grid import summary,recipe_index,all_families,FINITE_FAMILIES,repairs,parse
from eda.models import MODELS
logging.disable(logging.CRITICAL)
ROOT=pathlib.Path(__file__).resolve().parent;R=ROOT/'reports'
base=collections.defaultdict(set);oldcounts=collections.Counter()
for l in (R/'model_modules_012_evidence.jsonl').open():
    x=json.loads(l)
    if x.get('passed') is True:base[x['family_id']].add(x['input_hash']);oldcounts[x['family_id']]+=1
assert sum(oldcounts.values())==53405
wave_dirs=[R/f'family_grid_attempt{k}' for k in range(1,5)]
patch=repairs();diode={}
for l in (R/'diode_sweep_revalidation.jsonl').open():
    x=json.loads(l)
    if x.get("id","").startswith("EDA4-"):diode[x['id']]=x
assert len(diode)==9800 and all(x['passed'] for x in diode.values())
res={};nrep=0;grade_min=100.;grade_count=0;non_grade=0;n=0
for d in wave_dirs:
    for meta in sorted(d.glob('D??-F??.json')):
        m=json.loads(meta.read_text());fid=m['family_id']
        assert fid not in res
        p=d/(fid+'.jsonl.gz')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==m['evidence_sha256']
        seen=set(base[fid]);slots=set();c=collections.Counter();min_grade=100.
        with gzip.open(p,'rt') as f:
            for l in f:
                x=json.loads(l);aid=x['id'];family,slot=parse(aid)
                assert family==fid and slot not in slots
                slots.add(slot)
                if fid=="D04-F10":
                    assert diode[aid]['input_hash']==x['input_hash'];x=diode[aid]
                elif aid in patch:
                    assert x.get('error')=='duplicate operative inputs' and x['input_hash']==patch[aid]['previous_duplicate_hash']
                    x=patch[aid];nrep+=1
                assert x['passed'] is True,(fid,aid,x)
                h=x['input_hash'];assert h not in seen,(fid,aid,h)
                seen.add(h);c['passed']+=1
                if x.get('grade') is None:c['exact_or_zero']+=1
                else:
                    g=x['grade'];assert g>=80.
                    c['graded']+=1;min_grade=min(g,min_grade)
        assert c['passed']==m['checked']
        res[fid]={'new_reference_checked':c['passed'],'new_reference_passed':c['passed'],'new_reference_failed':0,
                  'graded':c['graded'],'exact_or_zero':c['exact_or_zero'],
                  'min_grade':min_grade if c['graded'] else None,
                  'untested_new_slots':9800-c['passed']}
        n+=c['passed'];grade_count+=c['graded'];non_grade+=c['exact_or_zero']
        if c['graded']:grade_min=min(grade_min,min_grade)
assert nrep==len(patch)==556
assert set(res)==set(recipe_index()) and len(res)==376
assert n==2737868 and grade_count+non_grade==n
rows=[]
for f in all_families():
    v=res.get(f,{})
    kind='reference_recipe' if f in res else 'blocked_exact_solver' if f not in MODELS else 'finite_semantic_space'
    rows.append({'family_id':f,'slots':10000,'original_distinct_reference_passed':oldcounts[f],
                 'new_reference_passed':v.get('new_reference_passed',0),
                 'new_reference_unvalidated':9800-v.get('new_reference_passed',0),
                 'new_status':kind,'new_minimum_relative_grade':v.get('min_grade'),
                 'qualification':'not_qualified'})
with (R/'family_grid_4m_traceability_summary.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
out={**summary(),'new_distinct_numerical_passed':n,'new_distinct_numerical_failures_unresolved':0,
     'new_graded_count':grade_count,'new_exact_or_zero_only':non_grade,'new_minimum_relative_grade':grade_min,
     'original_distinct_numerical_passed':53405,'original_nominal_api_extra_passes':22995,
     'original_exact_solver_blocked':3600,'combined_distinct_numerical_passed':n+53405,
     'combined_numerical_exercised_including_repeated_nominal':n+76400,
     'combined_not_distinct_numerically_validated':4000000-n-53405,
     'new_untested_recipe_slots':376*9800-n,'new_finite_semantic_slots':6*9800,'new_exact_solver_blocked_slots':18*9800,
     'repaired_duplicate_cases':nrep,'tightened_diode_solver_cases':9800,'baseline_diode_reference_rechecked':140,
     'wave_count':4,'original_reference_input_hashes_checked':53405,
     'scope':'Synthetic independent-formula/constructed reference comparisons. Not foundry/industry qualification.',
     'family_evidence':res}
(R/'family_grid_4m_validation_summary.json').write_text(json.dumps(out,indent=2))
print(json.dumps({k:v for k,v in out.items() if k!='family_evidence'},indent=2))
