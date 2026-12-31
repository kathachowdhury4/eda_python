"""Audit only new 018 batches, cryptographically preserve all saved 017 batches."""
import collections,csv,gzip,hashlib,json,os,pathlib,sys,zipfile,math
from campaign017 import OUT,R,candidates,prior,read_commit
from eda.catalog import DATA
from eda.family_grid import parse,repairs
from eda.reference_quality import check_existing,grade_checks,MIN_REFERENCE_GRADE
ROOT=R.parent
def key(path):return 'eda_python/'+path.relative_to(ROOT).as_posix()
def main(prev_archive):
    old=json.loads((R/'family_grid_4m_validation_017.json').read_text())
    history=json.loads((R/'grade95_historical018.json').read_text())
    assert history['prior_evidence_count']==old['combined_distinct_validated'] and history['prior_cases_requiring_remediation']==0
    with zipfile.ZipFile(prev_archive) as z:saved=json.loads(z.read('SHA256_MANIFEST.json'))
    prior_paths={name for name in saved if '/family_grid_campaign017/' in name}
    for name in sorted(prior_paths):
        p=ROOT/name.removeprefix('eda_python/')
        assert hashlib.sha256(p.read_bytes()).hexdigest()==saved[name],name
    permitted={f for _,f,_ in candidates()};counts=collections.Counter();details={};minima=[];nrepair=0;commits=0
    table=repairs();initial=dict(table);quality_detail=collections.defaultdict(lambda:{'checked':0,'graded':0,'exact_or_zero':0,'passed95':0,'below95_or_invalid':0,'minimum_grade':None})
    for folder in sorted(OUT.glob('D??-F??')):
        fid=folder.name;assert fid in permitted
        paths=sorted(folder.glob('[0-9]*'));new=[p for p in paths if key(p/'manifest.json') not in prior_paths]
        if not new:continue
        seen,slots=prior(fid);c=collections.Counter()
        for p in paths:
            m=json.loads((p/'manifest.json').read_text());raw=(p/'cases.jsonl.gz').read_bytes()
            if key(p/'manifest.json') in prior_paths:
                # Immutable rows were fully audited in 017 and regraded above.
                for row in map(json.loads,gzip.decompress(raw).splitlines()):
                    family,s=parse(row['id']);assert family==fid and s not in slots;slots.add(s)
                    if row.get('passed') is True:
                        h=row['input_hash'];assert h not in seen;seen.add(h)
                continue
            m=read_commit(p,fid,seen,slots)
            for row in map(json.loads,gzip.decompress(raw).splitlines()):
                if row.get('passed') is not True:continue
                checks=check_existing(row['checks']);g=grade_checks(checks)
                assert all(q['passed'] for q in checks.values()),row['id']
                assert g is None or g>=MIN_REFERENCE_GRADE
                if g is not None:
                    assert math.isclose(g,row['grade'],rel_tol=1e-12,abs_tol=1e-12)
                    q=quality_detail[fid];q['minimum_grade']=g if q['minimum_grade'] is None else min(g,q['minimum_grade'])
                q=quality_detail[fid];q['checked']+=1;q['passed95']+=1;q['graded' if g is not None else 'exact_or_zero']+=1
            c.update(m['counts']);nrepair+=m['repairs'];commits+=1
            if m['minimum_grade'] is not None:minima.append(m['minimum_grade'])
        if c:details[fid]=dict(c);counts.update(c)
    assert all(table[k]==v for k,v in initial.items())
    p=DATA/'family_grid_duplicate_repairs.json';tmp=p.with_suffix('.tmp');tmp.write_text(json.dumps(table,separators=(',',':'),allow_nan=False));os.replace(tmp,p)
    with (R/'family_grid_4m_traceability_017.csv').open() as f:rows=list(csv.DictReader(f))
    for r in rows:
        delta=details.get(r['family_id'],{}).get('passed',0)
        for k in ('original_distinct_validated','extension_distinct_validated','extension_unvalidated','total_distinct_validated'):r[k]=int(r[k])
        r['extension_distinct_validated']+=delta;r['extension_unvalidated']-=delta;r['total_distinct_validated']+=delta
        assert r['extension_unvalidated']>=0
    total=old['combined_distinct_validated']+counts['passed'];assert sum(r['total_distinct_validated'] for r in rows)==total
    with (R/'family_grid_4m_traceability_018.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result={**old,'new_extension_attempts':counts['checked'],'new_extension_distinct_validated':counts['passed'],'new_extension_failures':counts['failed'],'new_extension_graded':counts['graded'],'new_extension_exact_or_zero':counts['exact_or_zero'],'new_extension_minimum_grade':min(minima) if minima else None,'new_original_distinct_validated':0,'extension_distinct_validated':old['extension_distinct_validated']+counts['passed'],'combined_distinct_validated':total,'combined_remaining':4000000-total,'extension_recipe_unvalidated':old['extension_recipe_unvalidated']-counts['passed'],'families_attempted_this_iteration':details,'new_repairs':nrepair,'atomic_commits':commits,'distinct_families_attempted':len(details),'minimum_grade_required':MIN_REFERENCE_GRADE,'all_validated_meet_95_or_exact':total,'cumulative_minimum_numeric_grade':min(history['minimum_numeric_grade'],min(minima) if minima else 100)}
    assert result['extension_recipe_unvalidated']+result['extension_blocked']+result['original_remaining']==result['combined_remaining']
    (R/'family_grid_4m_validation_018.json').write_text(json.dumps(result,indent=2))
    for fid,q in quality_detail.items():
        h=history['by_family'][fid]
        for k in ('checked','graded','exact_or_zero','passed95','below95_or_invalid'):h[k]+=q[k]
        if q['minimum_grade'] is not None:h['minimum_grade']=min(h['minimum_grade'],q['minimum_grade']) if h['minimum_grade'] is not None else q['minimum_grade']
    assert sum(v['passed95'] for v in history['by_family'].values())==total
    quality={'minimum_grade_required':95,'validated_reference_cases':total,'graded':sum(v['graded'] for v in history['by_family'].values()),'zero_or_exact':sum(v['exact_or_zero'] for v in history['by_family'].values()),'minimum_numeric_grade':result['cumulative_minimum_numeric_grade'],'families_with_reference_evidence':len(history['by_family']),'by_family':history['by_family'],'qualification':'scoped reference agreement only; not manufacturing qualification'}
    (R/'grade95_cumulative018.json').write_text(json.dumps(quality,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k!='families_attempted_this_iteration'},indent=2))
if __name__=='__main__':main(sys.argv[1])
