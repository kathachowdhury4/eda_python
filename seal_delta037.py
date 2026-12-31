"""Incremental evidence audit using the already sealed checkpoint 036 baseline."""
import collections,gzip,hashlib,json,zipfile,math
from pathlib import Path
P=Path('reports/upgrade036');R=Path('reports/upgrade037');OUT=Path.cwd().parent.parent/'deliverables'
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def main():
    known=json.loads((P/'campaign_snapshot_manifest.json').read_text());base=json.loads((P/'campaign_delta_snapshot.json').read_text())
    with zipfile.ZipFile(OUT/'EDA_Upgrade_Campaign_Evidence_036_Delta.zip') as z:known.update(json.loads(z.read('SHA256_MANIFEST.json')))
    paths=[p for p in sorted(list((P/'campaign').rglob('*.manifest.json'))+list((R/'campaign').rglob('*.manifest.json'))) if str(p) not in known]
    fids={p.parent.name for p in paths};seen={f:set() for f in fids};slots={f:set() for f in fids};counts=collections.Counter();by={};files=[];minimum=100.
    admitted=set(json.loads((P/'admissions.json').read_text()))|set(json.loads((R/'admissions.json').read_text()))|{x['family_id'] for x in json.loads((P/'family_register.json').read_text()) if x['candidate_status']=='validated_035'}
    # Only replay prior raw inputs for overlapping families; baseline itself was already audited.
    for m in sorted((P/'campaign').rglob('*.manifest.json')):
        if m.parent.name not in fids or str(m) not in known:continue
        d=m.with_name(m.name.replace('.manifest.json','.gz'));assert sha(m)==known[str(m)] and sha(d)==known[str(d)]
        with gzip.open(d,'rt') as z:
            for r in map(json.loads,z):
                slots[m.parent.name].add(r['slot'])
                if r['status']=='passed':seen[m.parent.name].add(r['input_hash'])
    for m in paths:
        v=json.loads(m.read_text());f=v['family_id'];d=m.with_name(m.name.replace('.manifest.json','.gz'));assert sha(d)==v['sha256'];assert f in admitted;actual=collections.Counter();b=by.setdefault(f,collections.Counter())
        with gzip.open(d,'rt') as z:
            for r in map(json.loads,z):
                assert r['family_id']==f and v['start']<=r['slot']<=v['end'] and r['slot'] not in slots[f]
                slots[f].add(r['slot']);s=r['status'];actual[s]+=1
                if s=='passed':
                    assert r['grade']>=95 and math.isfinite(r['grade']) and r['physical_checks'] and all(r['physical_checks'].values());assert all(len(r[k])==64 for k in ('input_hash','actual_sha256','reference_sha256','solver_output_sha256'))
                    if r['input_hash'] in seen[f]:s='duplicate_across_chunks'
                    else:seen[f].add(r['input_hash']);minimum=min(minimum,r['grade'])
                counts[s]+=1;b[s]+=1
        assert dict(actual)==v['counts'] and sum(actual.values())==v['end']-v['start']+1;files.extend([m,d])
    n=base['total_attempted']+sum(counts.values());p=base['total_passed']+counts['passed']
    snap=dict(target=4000000,attempted=n,distinct_upgraded_passed=p,remaining=4000000-p,minimum_passing_grade=min(base['minimum_grade'],minimum),new_attempted=sum(counts.values()),new_passed=counts['passed'],new_counts=dict(counts),new_families={f:dict(b) for f,b in by.items()},baseline_attempted=base['total_attempted'],baseline_passed=base['total_passed'],new_chunks=len(paths),qualification='independent scope; no previous core evidence')
    dest=OUT/'EDA_Upgrade_Campaign_Evidence_037_Increment.zip'
    manifest={str(x):sha(x) for x in files}
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_STORED) as z:
        for x in files:z.write(x,str(x))
        z.writestr('SHA256_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('AUDIT_SUMMARY.json',json.dumps(snap,indent=2))
    with zipfile.ZipFile(dest) as z:assert z.testzip() is None
    (R/'campaign_increment_snapshot.json').write_text(json.dumps(snap,indent=2));print(json.dumps(snap,indent=2),flush=True)
if __name__=='__main__':main()
