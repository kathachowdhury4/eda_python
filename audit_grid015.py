"""Recheck all committed checkpoint 015 rows against disjoint prior allocations."""
import csv,collections,gzip,hashlib,json,pathlib,math,os
from resume_grid015 import load_prior,BASE,META
from eda.family_grid import parse,summary,all_families,configuration
R=pathlib.Path(__file__).parent/'reports'; D=R/'family_grid_resume015'
counts=collections.Counter(); detail={}; minimum=100.
for p in sorted(D.glob('D??-F??.json')):
    m=json.loads(p.read_text());fid=m['family_id']; raw=(D/(fid+'.jsonl.gz')).read_bytes();assert hashlib.sha256(raw).hexdigest()==m['evidence_sha256']
    seen,slots=load_prior(fid);new=collections.Counter()
    for x in map(json.loads,gzip.decompress(raw).splitlines()):
        f,s=parse(x['id']);assert f==fid and s not in slots;slots.add(s);new['checked']+=1
        if x.get('passed') is not True:new['failed']+=1;continue
        assert x['input_hash'] not in seen;seen.add(x['input_hash']);assert configuration(fid,s)['input_hash']==x['input_hash']
        assert x['checks'] and all(v['passed'] is True for v in x['checks'].values())
        new['passed']+=1
        if x['grade'] is None:new['exact_or_zero']+=1
        else: assert x['grade']>=80;new['graded']+=1;minimum=min(minimum,x['grade'])
    for k in ('checked','passed','failed','graded','exact_or_zero'):assert new[k]==m.get(k,0),(fid,k)
    counts.update(new);detail[fid]=dict(new)
orig=list(map(json.loads,(R/'original_reconciliation015.jsonl').open()));assert len(orig)==740 and len({x['allocation_id'] for x in orig})==740
original_count=sum(map(len,BASE.values()));assert original_count==54145
old_summary=json.loads((R/'family_grid_4m_validation_summary.json').read_text())
ext14=json.loads((R/'family_grid_extended014/summary.json').read_text());assert ext14['passed']==58800
new_count=old_summary['new_distinct_numerical_passed']+ext14['passed']+counts['passed'];total=original_count+new_count
rows=[]
for f in all_families():
    old=old_summary['family_evidence'].get(f,{})
    prev=old.get('new_reference_passed',0); ext=next((x['passed'] for x in ext14['families'] if x['family_id']==f),0)
    p=prev+ext+detail.get(f,{}).get('passed',0)
    rows.append({'family_id':f,'original_distinct_validated':len(BASE[f]),'extension_distinct_validated':p,'extension_unvalidated':9800-p,'total_distinct_validated':len(BASE[f])+p,'qualification':'not_qualified'})
assert sum(x['total_distinct_validated'] for x in rows)==total
with (R/'family_grid_4m_traceability_015.csv').open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
result={**summary(),'original_distinct_validated':original_count,'new_original_distinct_validated':len(orig),'extension_distinct_validated':new_count,'new_extension_distinct_validated':counts['passed'],'new_extension_attempts':counts['checked'],'new_extension_failures':counts['failed'],'new_extension_graded':counts['graded'],'new_extension_exact_or_zero':counts['exact_or_zero'],'new_extension_minimum_grade':minimum,'combined_distinct_validated':total,'combined_remaining':4000000-total,'extension_recipe_unvalidated':3743600-new_count,'extension_blocked':176400,'original_remaining':80000-original_count,'original_blocked':3600,'families_completed_this_iteration':detail,'brd_requirements':len(json.loads((R.parent/'data/brd_requirement_design_trace.json').read_text())),'family_python_files':len(list((R.parent/'eda/family_modules').glob('d??_f??.py'))),'qualification':'not_qualified'}
assert result['extension_recipe_unvalidated']+result['extension_blocked']+result['original_remaining']==result['combined_remaining']
(R/'family_grid_4m_validation_015.json').write_text(json.dumps(result,indent=2));print(json.dumps(result,indent=2))
