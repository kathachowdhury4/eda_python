"""Audit all atomic commits and reconcile checkpoint 017 against 016."""
import collections,csv,json,pathlib,os
from campaign017 import OUT,R,candidates,prior,read_commit
from eda.catalog import DATA
from eda.family_grid import repairs

def main():
    old=json.loads((R/'family_grid_4m_validation_016.json').read_text())
    permitted={f for _,f,_ in candidates()}
    counts=collections.Counter();details={};minima=[];nrepair=0;commits=0
    table=repairs();initial=dict(table)
    for folder in sorted(OUT.glob('D??-F??')):
        fid=folder.name;assert fid in permitted
        seen,slots=prior(fid)
        c=collections.Counter();expected_seq=0
        for p in sorted(folder.glob('[0-9]*')):
            assert p.name==f'{expected_seq:05d}'
            m=read_commit(p,fid,seen,slots);expected_seq+=1
            c.update(m['counts']);nrepair+=m['repairs'];commits+=1
            if m['minimum_grade'] is not None:minima.append(m['minimum_grade'])
        if c:details[fid]=dict(c);counts.update(c)
    assert all(table[k]==v for k,v in initial.items())
    # Repair data are included in committed folders. The master table changes
    # only after full audit, and previous accepted mappings are immutable.
    p=DATA/'family_grid_duplicate_repairs.json';tmp=p.with_suffix('.tmp')
    tmp.write_text(json.dumps(table,separators=(',',':'),allow_nan=False));os.replace(tmp,p)
    with (R/'family_grid_4m_traceability_016.csv').open() as f:rows=list(csv.DictReader(f))
    for r in rows:
        delta=details.get(r['family_id'],{}).get('passed',0)
        for k in ('original_distinct_validated','extension_distinct_validated','extension_unvalidated','total_distinct_validated'):r[k]=int(r[k])
        r['extension_distinct_validated']+=delta;r['extension_unvalidated']-=delta;r['total_distinct_validated']+=delta
        assert r['extension_unvalidated']>=0
    total=old['combined_distinct_validated']+counts['passed']
    assert sum(r['total_distinct_validated'] for r in rows)==total
    with (R/'family_grid_4m_traceability_017.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    result={**old,'new_extension_attempts':counts['checked'],'new_extension_distinct_validated':counts['passed'],'new_extension_failures':counts['failed'],'new_extension_graded':counts['graded'],'new_extension_exact_or_zero':counts['exact_or_zero'],'new_extension_minimum_grade':min(minima) if minima else None,'new_original_distinct_validated':0,'extension_distinct_validated':old['extension_distinct_validated']+counts['passed'],'combined_distinct_validated':total,'combined_remaining':4000000-total,'extension_recipe_unvalidated':old['extension_recipe_unvalidated']-counts['passed'],'families_attempted_this_iteration':details,'new_repairs':nrepair,'atomic_commits':commits,'distinct_families_attempted':len(details)}
    assert result['extension_recipe_unvalidated']+result['extension_blocked']+result['original_remaining']==result['combined_remaining']
    (R/'family_grid_4m_validation_017.json').write_text(json.dumps(result,indent=2))
    print(json.dumps({k:v for k,v in result.items() if k!='families_attempted_this_iteration'},indent=2))
if __name__=='__main__':main()
