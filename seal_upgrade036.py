"""Immutable campaign snapshot with per-slot independent validation audit."""
import collections,gzip,hashlib,json,math,zipfile
from pathlib import Path
ROOT=Path('.');R=ROOT/'reports/upgrade036';C=R/'campaign';OUT=Path.cwd().parent.parent/'deliverables'
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    # Capture a fixed list of already committed chunks, never partial worker output.
    paths=sorted(C.rglob('*.manifest.json'));summary=json.loads((R/'summary.json').read_text());admitted=set(json.loads((R/'admissions.json').read_text()))
    old=set(x['family_id'] for x in json.loads((R/'family_register.json').read_text()) if x['candidate_status']=='validated_035')
    registry=json.loads((R/'family_register.json').read_text());fids={r['family_id'] for r in registry};assert len(fids)==400
    counters=collections.Counter();by={};files=[];allids=set();minimum=100.
    for p in paths:
        m=json.loads(p.read_text());f=m['family_id'];assert f in fids
        d=p.with_name(p.name.replace('.manifest.json','.gz'));assert sha(d)==m['sha256']
        if f not in by:by[f]={'counts':collections.Counter(),'seen':set(),'slots':set(),'minimum_grade':100.}
        b=by[f];actual=collections.Counter()
        with gzip.open(d,'rt') as s:
            for row in map(json.loads,s):
                assert row['family_id']==f;slot=row['slot'];assert m['start']<=slot<=m['end'] and slot not in b['slots'];b['slots'].add(slot)
                stat=row['status'];actual[stat]+=1
                if stat=='passed':
                    assert f in admitted|old, f
                    assert row['grade']>=95 and math.isfinite(row['grade']) and row['physical_checks'] and all(row['physical_checks'].values())
                    assert all(len(row[k])==64 for k in ('input_hash','actual_sha256','reference_sha256','solver_output_sha256'))
                    uid=row['id'];assert uid not in allids;allids.add(uid)
                    h=row['input_hash']
                    if h in b['seen']:stat='duplicate_across_chunks'
                    else:b['seen'].add(h);minimum=min(minimum,row['grade']);b['minimum_grade']=min(b['minimum_grade'],row['grade'])
                b['counts'][stat]+=1;counters[stat]+=1
        assert dict(actual)==m['counts'] and sum(actual.values())==m['end']-m['start']+1
        files.extend([p,d])
    snap=dict(target=4000000,attempted=sum(counters.values()),distinct_upgraded_passed=counters['passed'],remaining=4000000-counters['passed'],minimum_passing_grade=minimum,counts=dict(counters),families={f:dict(counts=dict(b['counts']),attempted=len(b['slots']),minimum_grade=b['minimum_grade'] if b['counts']['passed'] else None) for f,b in by.items()},chunks=len(paths),qualification='bounded independent upgraded-model evidence; excludes previous accepted core cases')
    (R/'campaign_snapshot.json').write_text(json.dumps(snap,indent=2))
    (R/'campaign_snapshot_manifest.json').write_text(json.dumps({str(f):sha(f) for f in files},indent=2))
    # Keep raw evidence archives below ~32 MiB, with their hash manifests.
    groups=[];g=[];size=0
    for i in range(0,len(files),2):
        pair=files[i:i+2];s=sum(p.stat().st_size for p in pair)
        if g and size+s>30*1024*1024:groups.append(g);g=[];size=0
        g+=pair;size+=s
    if g:groups.append(g)
    for i,g in enumerate(groups,1):
        dest=OUT/f'EDA_Upgrade_Campaign_Evidence_036_Part{i:02d}.zip'
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_STORED) as z:
            for p in g:z.write(p,str(p))
            z.writestr('SHA256_MANIFEST.json',json.dumps({str(p):sha(p) for p in g},indent=2))
        with zipfile.ZipFile(dest) as z:assert z.testzip() is None
        print(dest.name,dest.stat().st_size,flush=True)
    print(json.dumps({k:v for k,v in snap.items() if k!='families'},indent=2),flush=True)
if __name__=='__main__':main()
