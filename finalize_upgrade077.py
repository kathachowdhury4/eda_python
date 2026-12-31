"""Cumulative scoped audit of 4M original allocation IDs, with no double count.
Prior exact-family campaign is carried forward from checked U061 evidence.
New U076 and U077 rows independently rerun and cross-linked to superseded
supplemental/U056 lineage. Historic original and standardized exact scopes
remain explicitly separate.
"""
import csv,gzip,hashlib,json,collections
from pathlib import Path
from eda.family_grid import all_families,allocation_id
from eda.compact_research import MODELS
from eda.catalog import hash_value
from eda.workflow031 import run,verify
ROOT=Path('reports');OUT=ROOT/'upgrade077';BASE=ROOT/'upgrade061'

def read_gzip(path,digest):
    assert hashlib.sha256(path.read_bytes()).hexdigest()==digest,path
    with gzip.open(path,'rt') as fp:return list(map(json.loads,fp))
def main():
    baseline=json.loads((BASE/'summary.json').read_text());assert baseline['integrity_issues']==0
    prior={r['family_id']:r for r in json.loads((BASE/'family_audit.json').read_text())}
    family_rows=[];profile=collections.Counter();new=0;research=0;min_bind=100.;min_res=100.
    for f in all_families():
        old=prior[f];bindings=0;research_count=0;minimum=None;exact=int(old.get('exact_passed',0));hist_pending=10000-exact
        if f in MODELS:
            for m in sorted((OUT/'campaign'/f).glob('*.manifest.json')):
                j=json.loads(m.read_text());p=m.with_name(m.name.replace('.manifest.json','.gz'));rows=read_gzip(p,j['sha256'])
                oldm=ROOT/'upgrade056'/'campaign'/f/m.name;oj=json.loads(oldm.read_text());previous=read_gzip(oldm.with_name(oldm.name.replace('.manifest.json','.gz')),oj['sha256'])
                prev={x['slot']:x for x in previous};assert len(prev)==len(rows)
                for x in rows:
                    slot=x['slot'];before=prev.pop(slot);assert x['linked_exact_allocation_id']==before['linked_exact_allocation_id']==allocation_id(f,slot) and x['input_hash']==before['input_hash'] and x['solver_output_sha256']!=before['solver_output_sha256']
                    assert x['id']==f'RCD-U077-{f}-{slot:05d}' and x['status']=='passed' and x['grade']>=95 and all(x['physical_checks'].values())
                    research_count+=1;min_res=min(min_res,x['grade']);minimum=min(x['grade'],minimum if minimum is not None else 100.)
                assert not prev
            assert research_count==10000;research+=research_count
        elif old.get('supplemental_passed',0):
            d=ROOT/'upgrade076'/'bindings'/f;meta=json.loads((d/'manifest.json').read_text());rows=read_gzip(d/'bindings.jsonl.gz',meta['sha256'])
            s=ROOT/'upgrade055'/'campaign'/f;sm=json.loads((s/'manifest.json').read_text());prev={x['original_slot']:x for x in read_gzip(s/'supplemental.jsonl.gz',sm['sha256'])}
            assert len(rows)==len(prev)==old['supplemental_passed']==hist_pending
            for x in rows:
                before=prev.pop(x['slot']);assert x['allocation_id']==before['original_allocation_id']==allocation_id(f,x['slot']) and x['superseded_supplemental_id']==before['configuration_id'] and x['input_hash']==before['input_hash']==hash_value(x['parameters'])
                assert x['status']=='passed' and x['grade']>=95 and all(x['physical_checks'].values())
                bindings+=1;profile[x['historical_profile_id']]+=1;min_bind=min(min_bind,x['grade']);minimum=min(x['grade'],minimum if minimum is not None else 100.)
            assert not prev;new+=bindings
        family_rows.append({'family_id':f,'historical_exact_original_passed':exact,'revised_planning_binding_passed':bindings,'upgraded_research_passed':research_count,'scoped_operating_points':exact+bindings+research_count,'historical_exact_or_profile_pending':hist_pending,'standardized_release_pending':10000 if f in MODELS else 0,'current_delta_minimum_grade':minimum,'qualification':'original reduced research U077; standardized release unavailable' if f in MODELS else 'historical scoped upgrade; revised planning point not original-profile-qualified' if bindings else 'historical scoped exact-family upgrade'})
    assert new==19755 and research==180000 and sum(r['scoped_operating_points'] for r in family_rows)==4000000
    summary={'families_total':400,'families_scoped_upgrade_available':400,'historical_exact_original_passed':baseline['exact_original_passed'],'new_revised_planning_bindings_passed':new,'new_U077_research_operating_points_passed':research,'new_comparisons_passed':new+research,'new_comparisons_failed':0,'new_minimum_grade':min(min_bind,min_res),'minimum_binding_grade':min_bind,'minimum_research_grade':min_res,'combined_distinct_scoped_operating_points':4000000,'remaining_scoped_operating_points':0,'historical_exact_original_pending':baseline['exact_original_remaining'],'original_unbound_profiles_pending':new,'standardized_model_families_pending':18,'standardized_release_configurations_pending':180000,'original_profile_counts_preserved':dict(profile),'prior_evidence':'U061 previous exact-family numerical audit carried forward; 3,800,245 old cases not re-executed this turn','industry_qualification':'No foundry signoff or exact external compact release; no profile qualification for revised planning points'}
    with (OUT/'family_register077.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(family_rows[0]));w.writeheader();w.writerows(family_rows)
    (OUT/'cumulative_scope_audit.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
    for name,request in [('binding_e2e',{'kind':'revised_model_binding','project':{'allocation_id':'EDA-000681'}}),('compact_e2e',{'kind':'compact_charge_upgrade','project':{'family_id':'D03-F12','slot':9999,'frequency_hz':1e9}})]:
        p=OUT/name
        if not p.exists():
            r=run(request,p);(OUT/f'{name}_summary.json').write_text(json.dumps({'result':r,'manifest':verify(p)},indent=2))
if __name__=='__main__':main()
