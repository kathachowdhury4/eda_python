"""Register only audited profile slots; re-execute exact source modules and update matrices."""
import collections,csv,json,hashlib,zipfile
from pathlib import Path
from eda.family_grid import originals
from eda.module_runtime import expected_binding
from eda.catalog import hash_value
from generate_model_modules import TEMPLATE
from eda import __version__
R=Path('reports');rows={x['allocation_id']:x for x in map(json.loads,(R/'original022_candidate_rows.jsonl').read_text().splitlines()) if x['passed']}
assert len(rows)==800
out=R/'original_profile023_replayed_022.jsonl';modules=R/'original_modules023_replayed_022.zip'
with zipfile.ZipFile(modules,'w',zipfile.ZIP_DEFLATED) as z,out.open('w') as w:
 for r in originals():
    aid=r['model_allocation_id']
    if aid not in rows:continue
    old=rows[aid];st,p,e=expected_binding(r);assert st=='synthetic_structured_reference' and hash_value(p)==old['input_hash']
    f=r['family_id'];src=TEMPLATE.format(aid=aid,fid=f,status=st,record=r,parameters=p,expected=e,revision=__version__)
    name='eda_python/model_files/'+aid.lower().replace('-','_')+'.py'
    ns={'__name__':'model_files.'+aid.lower().replace('-','_')};exec(compile(src,name,'exec'),ns)
    v=ns['validate']();assert v['passed'] is True and v['input_hash']==old['input_hash'] and v['output_hash']==old['output_hash'] and v['checks']==old['checks']
    w.write(json.dumps({**v,'file':name,'source_sha256':hashlib.sha256(src.encode()).hexdigest()},allow_nan=False)+'\n');z.writestr(name,src)
with zipfile.ZipFile(modules) as z:assert len(z.namelist())==len(rows) and z.testzip() is None
details=collections.Counter(x['family_id'] for x in rows.values());q=json.loads((R/'grade95_cumulative023.json').read_text());s=json.loads((R/'family_grid_4m_validation_023.json').read_text())
assert s['new_original_distinct_validated']==0
for x in rows.values():
 h=q['by_family'][x['family_id']];h['checked']+=1;h['passed95']+=1
 g=x['grade']
 if g is None:h['exact_or_zero']+=1;q['zero_or_exact']+=1
 else:
    h['graded']+=1;q['graded']+=1;h['minimum_grade']=min(h['minimum_grade'] if h['minimum_grade'] is not None else 100,g);q['minimum_numeric_grade']=min(q['minimum_numeric_grade'],g)
q['validated_reference_cases']+=len(rows)
s['new_original_distinct_validated']=len(rows);s['original_distinct_validated']+=len(rows);s['original_remaining']-=len(rows);s['combined_distinct_validated']+=len(rows);s['combined_remaining']-=len(rows);s['all_validated_meet_95_or_exact']+=len(rows);s['cumulative_minimum_numeric_grade']=q['minimum_numeric_grade']
assert q['validated_reference_cases']==s['combined_distinct_validated']==sum(v['passed95'] for v in q['by_family'].values())
path=R/'family_grid_4m_traceability_023.csv'
with path.open() as stream:trace=list(csv.DictReader(stream))
for r in trace:
    n=details[r['family_id']];r['original_distinct_validated']=int(r['original_distinct_validated'])+n;r['total_distinct_validated']=int(r['total_distinct_validated'])+n
assert sum(r['total_distinct_validated'] for r in trace)==s['combined_distinct_validated']
with path.open('w',newline='') as stream:
    w=csv.DictWriter(stream,fieldnames=list(trace[0]));w.writeheader();w.writerows(trace)
for name,data in [('grade95_cumulative023.json',q),('family_grid_4m_validation_023.json',s)]: (R/name).write_text(json.dumps(data,indent=2))
print("registered",len(rows),"original passes; total",s['combined_distinct_validated'])
