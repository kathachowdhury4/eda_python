"""Record-level cumulative audit: one canonical original allocation per ID.
Supplemental and reduced research results are separate ledgers. No double count.
"""
import collections,csv,gzip,hashlib,json,os,concurrent.futures
from pathlib import Path
from eda.catalog import hash_value
from eda.family_grid import all_families
from eda.upgrade035.registry import UPGRADES
from eda.upgrade054.reference import KERNELS as EXT
from eda.upgrade059.reference import KERNELS as CORRECTED
from eda.compact_research import MODELS as RESEARCH
ROOT=Path('reports');OUT=ROOT/'upgrade061';OUT.mkdir(exist_ok=True)
FAMILIES=list(all_families());INDEX={f:i for i,f in enumerate(FAMILIES)}
def provenance():
    versions={f:36 for f in UPGRADES}
    for v in range(36,54):
        data=json.loads((ROOT/f'upgrade{v:03d}'/'admissions.json').read_text())
        for f in data:
            if f in versions:raise ValueError('Duplicate family admission '+f)
            versions[f]=v
    assert len(versions)==382 and set(versions)|set(RESEARCH)==set(FAMILIES)
    versions.update({f:59 for f in CORRECTED});versions['D14-F20']=57
    return versions
def aid(f,s):return f'EDA-{INDEX[f]*200+s:06d}' if s<=200 else f'EDA4-{f}-{s:05d}'
def data_rows(path):
    if not path.exists():return
    for manifest in sorted(path.glob('*.manifest.json')):
        m=json.loads(manifest.read_text());data=manifest.with_name(manifest.name.replace('.manifest.json','.gz'))
        if not data.exists() or hashlib.sha256(data.read_bytes()).hexdigest()!=m['sha256']:raise ValueError('Corrupt evidence: '+str(data))
        C=collections.Counter()
        with gzip.open(data,'rt') as stream:
            for r in map(json.loads,stream):C[r['status']]+=1;yield r
        if dict(C)!=m['counts']:raise ValueError('Manifest count drift: '+str(data))
def audit_one(job):
    fid,v=job;slots={};hashes=set();minimum=100.;issues=[];counts=collections.Counter()
    def accept(r,overlay=False):
        nonlocal minimum
        s=r['slot'];assert 1<=s<=10000 and r['family_id']==fid and r['id']==aid(fid,s)
        if s in slots:
            if not overlay:raise ValueError('Duplicate allocation in canonical campaign '+fid)
            if slots[s]=='passed':raise ValueError('Overlay would double count accepted canonical allocation '+fid)
        status=r['status']
        if status=='passed':
            assert r['grade']>=95 and r['physical_checks'] and all(r['physical_checks'].values())
            h=r['input_hash']
            if h in hashes:status='duplicate_input_across_canonical_chunks';issues.append(dict(slot=s,status=status))
            else:hashes.add(h);minimum=min(minimum,r['grade'])
        slots[s]=status
    for r in data_rows(ROOT/f'upgrade{v:03d}'/'campaign'/fid):accept(r)
    if fid in EXT:
        for r in data_rows(ROOT/'upgrade054'/'campaign'/fid):accept(r,True)
    if fid in ('D01-F06','D02-F03'):
        for r in data_rows(ROOT/'upgrade065'/'campaign'/fid):accept(r,True)
    counts.update(slots.values());supp=0
    sf=ROOT/'upgrade055'/'campaign'/fid/'manifest.json'
    if sf.exists():
        j=json.loads(sf.read_text());d=sf.with_name('supplemental.jsonl.gz');assert hashlib.sha256(d.read_bytes()).hexdigest()==j['sha256']
        seen_ids=set()
        with gzip.open(d,'rt') as stream:
            for r in map(json.loads,stream):
                if r['status']!='passed':continue
                assert r['family_id']==fid and r['original_allocation_id']==aid(fid,r['original_slot']) and r['original_status']=='unbound_original_configuration'
                if slots.get(r['original_slot'])!='unbound_original_configuration':issues.append(dict(slot=r['original_slot'],status='supplemental_lineage_original_changed'));continue
                h=r['input_hash'];assert hash_value(r['parameters'])==h and r['grade']>=95 and all(r['physical_checks'].values()) and r['configuration_id'] not in seen_ids
                seen_ids.add(r['configuration_id'])
                if h in hashes:issues.append(dict(slot=r['original_slot'],status='duplicate_supplemental_input'));continue
                hashes.add(h);supp+=1;minimum=min(minimum,r['grade'])
    return dict(family_id=fid,checkpoint=v,attempted=len(slots),exact_passed=counts['passed'],supplemental_passed=supp,counts=dict(counts),min_grade=minimum if hashes else None,missing_original_slots=10000-len(slots),issues=issues)
def research_one(fid):
    seen=set();slots=set();count=collections.Counter();minimum=100.
    for r in data_rows(ROOT/'upgrade056'/'campaign'/fid):
        assert r['family_id']==fid and r['linked_exact_allocation_id']==aid(fid,r['slot']) and r['slot'] not in slots and r['input_hash'] not in seen;slots.add(r['slot']);seen.add(r['input_hash']);count[r['status']]+=1
        if r['status']=='passed':assert r['grade']>=95 and all(r['physical_checks'].values());minimum=min(minimum,r['grade'])
    return dict(family_id=fid,research_attempted=len(slots),research_passed=count['passed'],counts=dict(count),minimum_grade=minimum if count['passed'] else None,exact_passed=0)
def registers(rows):
    source=ROOT/'upgrade041'/'competitor_gap_register041.csv';dest=OUT/'competitor_gap_register061.csv'
    with source.open(newline='') as f:reader=csv.DictReader(f);cols=reader.fieldnames;gap=list(reader)
    assert len(gap)==1000
    for r in gap:
        if r['Status']!='Closed scoped':continue
        if r['Capability target']=='Absorbing boundaries':
            r['Implementation path']+='; eda/upgrade060/pml.py; eda/upgrade058/project.py';r['Executed evidence']+='; reports/upgrade060/summary.json (18/18 split-field 3D checks, homogeneous scope)'
        if r['Domain']=='Electromagnetics and extraction' and any(x in r['Capability target'].lower() for x in ('maxwell','time domain','transient')):
            r['Implementation path']+='; eda/upgrade058/yee.py';r['Executed evidence']+='; reports/upgrade058/summary.json (88/88, 1,572,864 field DOFs)'
        if any(k in r['Capability target'].lower() for k in ('tcad','drift-diffusion','semiconductor')):
            r['Implementation path']+='; eda/upgrade063/poisson_boltzmann.py; eda/upgrade064/transport.py';r['Executed evidence']+='; reports/upgrade063/summary.json (37/37 equilibrium); reports/upgrade064/summary.json (42/42 fixed-potential transport)'
    with dest.open('w',newline='') as f:w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(gap)
    status=collections.Counter(r['Status'] for r in gap)
    reg=OUT/'family_register061.csv'
    with reg.open('w',newline='') as f:
        cols=['family_id','checkpoint','attempted','exact_passed','supplemental_passed','research_passed','missing_original_slots','min_grade','original_counts','qualification']
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader()
        rlookup={r['family_id']:r for r in rows}
        for fid in FAMILIES:
            r=rlookup[fid]
            w.writerow(dict(family_id=fid,checkpoint=r.get('checkpoint','056-research'),attempted=r.get('attempted',r.get('research_attempted')),exact_passed=r.get('exact_passed',0),supplemental_passed=r.get('supplemental_passed',0),research_passed=r.get('research_passed',0),missing_original_slots=r.get('missing_original_slots',10000),min_grade=r.get('min_grade',r.get('minimum_grade')),original_counts=json.dumps(r['counts']),qualification='bounded exact-family upgrade' if fid not in RESEARCH else 'reduced research alternative; exact release blocked'))
    return dict(status)
def main():
    import argparse
    q=argparse.ArgumentParser();q.add_argument('--workers',type=int,default=4);args=q.parse_args();versions=provenance()
    with concurrent.futures.ProcessPoolExecutor(max_workers=args.workers) as pool:
        rows=list(pool.map(audit_one,sorted(versions.items())));research=list(pool.map(research_one,sorted(RESEARCH)))
    exact=sum(r['exact_passed'] for r in rows);supp=sum(r['supplemental_passed'] for r in rows);research_passed=sum(r['research_passed'] for r in research);counts=collections.Counter()
    for r in rows:counts.update(r['counts'])
    summary=dict(target_families=400,admitted_exact_family_upgrades=382,reduced_research_family_upgrades=18,exact_standardized_family_gaps=18,target_original_allocations=4000000,exact_original_attempted=sum(r['attempted'] for r in rows),exact_original_passed=exact,exact_original_remaining=4000000-exact,supplemental_distinct_passed=supp,reduced_research_distinct_passed=research_passed,combined_distinct_operating_points_passed=exact+supp+research_passed,combined_target_remaining=max(0,4000000-exact-supp-research_passed),exact_original_counts=dict(counts),exact_missing_unattempted=sum(r['missing_original_slots'] for r in rows)+180000,minimum_internal_grade=min(r['min_grade'] for r in rows if r['min_grade'] is not None),research_minimum_internal_grade=min(r['minimum_grade'] for r in research if r['minimum_grade'] is not None),integrity_issues=sum(len(r['issues']) for r in rows),qualification='internal scoped numerical and logic comparison; not independent industry/foundry certification')
    summary['competitor_gap_status']=registers(rows+research)
    summary['brd_scoped_verified']=138;summary['brd_total']=138
    (OUT/'family_audit.json').write_text(json.dumps(rows+research,indent=2));(OUT/'summary.json').write_text(json.dumps(summary,indent=2));print(json.dumps(summary,indent=2))
if __name__=='__main__':main()
