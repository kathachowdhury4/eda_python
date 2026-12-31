"""Replay new raw evidence, deduplicate across immutable slots, seal bounded ZIP parts."""
import collections,gzip,hashlib,json,zipfile,math
from pathlib import Path
P=Path('reports/upgrade036');R=Path('reports/upgrade037');S=Path('reports/upgrade038');T=Path('reports/upgrade039');U=Path('reports/upgrade040');V=Path('reports/upgrade041');OUT=Path.cwd().parent.parent/'deliverables'
def sha(x):return hashlib.sha256(x.read_bytes()).hexdigest()
def main():
    known=json.loads((P/'campaign_snapshot_manifest.json').read_text());base=json.loads((U/'campaign_increment_snapshot.json').read_text());prior=json.loads((T/'campaign_increment_snapshot.json').read_text())
    for name in ('EDA_Upgrade_Campaign_Evidence_036_Delta.zip','EDA_Upgrade_Campaign_Evidence_037_Increment.zip',*prior['archives'],*base['archives']):
        with zipfile.ZipFile(OUT/name) as z:known.update(json.loads(z.read('SHA256_MANIFEST.json')))
    allpaths=sorted(p for root in (P,R,S,T,U,V) for p in (root/'campaign').rglob('*.manifest.json'))
    paths=[p for p in allpaths if str(p) not in known];fids={p.parent.name for p in paths};seen={f:set() for f in fids};slots={f:set() for f in fids}
    counts=collections.Counter();by={};files=[];minimum=100.
    admitted=set().union(*(set(json.loads((root/'admissions.json').read_text())) for root in (P,R,S,T,U,V)))|{x['family_id'] for x in json.loads((P/'family_register.json').read_text()) if x['candidate_status']=='validated_035'}
    for m in allpaths:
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
    n=base['attempted']+sum(counts.values());p=base['distinct_upgraded_passed']+counts['passed']
    snap=dict(target=4000000,attempted=n,distinct_upgraded_passed=p,remaining=4000000-p,minimum_passing_grade=min(base['minimum_passing_grade'],minimum),new_attempted=sum(counts.values()),new_passed=counts['passed'],new_counts=dict(counts),new_families={f:dict(b) for f,b in by.items()},baseline_attempted=base['attempted'],baseline_passed=base['distinct_upgraded_passed'],new_chunks=len(paths),qualification='independent bounded upgrade scope; no previous core evidence')
    # Keep compressed evidence parts below 24 MB, maintaining raw compressed file identity.
    parts=[];part=[];size=0
    for i in range(0,len(files),2):
        pair=files[i:i+2];s=sum(x.stat().st_size for x in pair)
        if part and size+s>24*1024**2:parts.append(part);part=[];size=0
        part+=pair;size+=s
    if part:parts.append(part)
    names=[]
    for i,part in enumerate(parts,1):
        dest=OUT/f'EDA_Upgrade_Campaign_Evidence_041_Part{i:02d}.zip';names.append(dest.name)
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_STORED) as z:
            for x in part:z.write(x,str(x))
            z.writestr('SHA256_MANIFEST.json',json.dumps({str(x):sha(x) for x in part},indent=2));z.writestr('AUDIT_SUMMARY.json',json.dumps(snap,indent=2))
        with zipfile.ZipFile(dest) as z:assert z.testzip() is None
    snap['archives']=names;(V/'campaign_increment_snapshot.json').write_text(json.dumps(snap,indent=2));print(json.dumps(snap,indent=2),flush=True)
if __name__=='__main__':main()
