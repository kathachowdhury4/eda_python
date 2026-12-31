"""Recompute checkpoint 016 totals from committed row-level evidence."""
import collections,csv,hashlib,json
from resume_grid016 import OUT,R,candidates,load_prior,audit

def main():
    old=json.loads((R/'family_grid_4m_validation_015.json').read_text())
    permitted={f for _,f,_ in candidates()};counts=collections.Counter();details={};minima=[]
    for p in sorted(OUT.glob('D??-F??.json')):
        m=json.loads(p.read_text());fid=m['family_id']
        assert fid==p.stem and fid in permitted
        raw=(OUT/(fid+'.jsonl.gz')).read_bytes()
        assert hashlib.sha256(raw).hexdigest()==m['sha256']
        c,g=audit(fid,raw,*load_prior(fid))
        assert c==m['counts'] and g==m['minimum_grade']
        details[fid]=c;counts.update(c)
        if g is not None:minima.append(g)
    with (R/'family_grid_4m_traceability_015.csv').open() as f:rows=list(csv.DictReader(f))
    for r in rows:
        fid=r['family_id'];delta=details.get(fid,{}).get('passed',0)
        for k in ('original_distinct_validated','extension_distinct_validated','extension_unvalidated','total_distinct_validated'):r[k]=int(r[k])
        r['extension_distinct_validated']+=delta;r['extension_unvalidated']-=delta;r['total_distinct_validated']+=delta
        assert r['extension_unvalidated']>=0
    total=old['combined_distinct_validated']+counts['passed']
    assert sum(r['total_distinct_validated'] for r in rows)==total
    with (R/'family_grid_4m_traceability_016.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
    summary={**old,'new_extension_attempts':counts['checked'],'new_extension_distinct_validated':counts['passed'],'new_extension_failures':counts['failed'],'new_extension_graded':counts['graded'],'new_extension_exact_or_zero':counts['exact_or_zero'],'new_extension_minimum_grade':min(minima) if minima else None,'new_original_distinct_validated':0,'extension_distinct_validated':old['extension_distinct_validated']+counts['passed'],'combined_distinct_validated':total,'combined_remaining':4000000-total,'extension_recipe_unvalidated':old['extension_recipe_unvalidated']-counts['passed'],'families_attempted_this_iteration':details}
    summary.pop('families_completed_this_iteration',None)
    assert summary['extension_recipe_unvalidated']+summary['extension_blocked']+summary['original_remaining']==summary['combined_remaining']
    (R/'family_grid_4m_validation_016.json').write_text(json.dumps(summary,indent=2))
    print(json.dumps({k:v for k,v in summary.items() if k!='families_attempted_this_iteration'},indent=2))
if __name__=='__main__':main()
