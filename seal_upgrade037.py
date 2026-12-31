"""Verify and seal committed 036/037 evidence without double counting earlier artifacts."""
import collections,gzip,hashlib,json,math,zipfile
from pathlib import Path
R=Path('reports/upgrade037');P=Path('reports/upgrade036');OUT=Path.cwd().parent.parent/'deliverables'
def digest(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    known=json.loads((P/'campaign_snapshot_manifest.json').read_text())
    with zipfile.ZipFile(OUT/'EDA_Upgrade_Campaign_Evidence_036_Delta.zip') as z:known.update(json.loads(z.read('SHA256_MANIFEST.json')))
    admitted=set(json.loads((P/'admissions.json').read_text()))|set(json.loads((R/'admissions.json').read_text()))|{x['family_id'] for x in json.loads((P/'family_register.json').read_text()) if x['candidate_status']=='validated_035'}
    paths=sorted(list((P/'campaign').rglob('*.manifest.json'))+list((R/'campaign').rglob('*.manifest.json')))
    counts=collections.Counter();families={};delta=[];min_grade=100.;delta_counts=collections.Counter();ids=set()
    for p in paths:
        m=json.loads(p.read_text());f=m['family_id'];data=p.with_name(p.name.replace('.manifest.json','.gz'));assert digest(data)==m['sha256']
        b=families.setdefault(f,dict(slots=set(),seen=set(),counts=collections.Counter(),minimum=100.));raw=collections.Counter();new=str(p) not in known
        for x in (p,data):
            if str(x) in known:assert digest(x)==known[str(x)]
            else:delta.append(x)
        with gzip.open(data,'rt') as z:
            for row in map(json.loads,z):
                assert row['family_id']==f and m['start']<=row['slot']<=m['end'] and row['slot'] not in b['slots'];b['slots'].add(row['slot']);stat=row['status'];raw[stat]+=1
                if stat=='passed':
                    assert f in admitted and math.isfinite(row['grade']) and row['grade']>=95 and row['physical_checks'] and all(row['physical_checks'].values())
                    assert all(len(row[k])==64 for k in ('actual_sha256','reference_sha256','solver_output_sha256','input_hash'))
                    assert row['id'] not in ids;ids.add(row['id'])
                    h=row['input_hash']
                    if h in b['seen']:stat='duplicate_across_chunks'
                    else:b['seen'].add(h);min_grade=min(min_grade,row['grade']);b['minimum']=min(b['minimum'],row['grade'])
                counts[stat]+=1;b['counts'][stat]+=1
                if new:delta_counts[stat]+=1
        assert dict(raw)==m['counts'] and sum(raw.values())==m['end']-m['start']+1
    snap=dict(target=4000000,attempted=sum(counts.values()),distinct_upgraded_passed=counts['passed'],remaining=4000000-counts['passed'],minimum_passing_grade=min_grade,counts=dict(counts),new_counts=dict(delta_counts),chunks=len(paths),families={f:dict(counts=dict(b['counts']),attempted=len(b['slots']),minimum_grade=b['minimum'] if b['counts']['passed'] else None) for f,b in families.items()},qualification='bounded independent upgraded-model evidence; not prior core evidence')
    (R/'campaign_snapshot.json').write_text(json.dumps(snap,indent=2));manifest={str(p):digest(p) for p in delta};(R/'campaign_delta_manifest.json').write_text(json.dumps(manifest,indent=2))
    dest=OUT/'EDA_Upgrade_Campaign_Evidence_037_Delta.zip'
    with zipfile.ZipFile(dest,'w',zipfile.ZIP_STORED) as z:
        for p in delta:z.write(p,str(p))
        z.writestr('SHA256_MANIFEST.json',json.dumps(manifest,indent=2));z.writestr('AUDIT_SUMMARY.json',json.dumps(snap,indent=2))
    with zipfile.ZipFile(dest) as z:assert z.testzip() is None
    print({k:v for k,v in snap.items() if k!='families'},flush=True)
if __name__=='__main__':main()
