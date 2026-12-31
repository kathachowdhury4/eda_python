"""Non-mutating closure audit. Counts only complete, authenticated campaign chunks.
Does not promote a model, unbound allocation, or external qualification gate.
"""
import argparse,csv,gzip,hashlib,json
from collections import Counter,defaultdict
from pathlib import Path
from eda.upgrade035.registry import UPGRADES
from eda.upgrade048.unified import cumulative_admissions,catalog
ROOT=Path('reports');OUT=ROOT/'upgrade048'
def dump(path,x):
    temp=path.with_suffix(path.suffix+'.tmp')
    temp.write_text(json.dumps(x,indent=2,allow_nan=False));temp.replace(path)
def audit_batch(batch,verify=False):
    folder=ROOT/f'upgrade{batch:03d}';expected=set(json.loads((folder/'admissions.json').read_text()));family={};counts=Counter();rejections=defaultdict(Counter)
    for fid in sorted(expected):
        seen=set();slots=set();c=Counter();grade=None
        manifests={m.name:m for m in (folder/'campaign'/fid).glob('*.manifest.json')}
        if batch==48:
            for m in (ROOT/'upgrade048_parallel'/'campaign'/fid).glob('*.manifest.json'):
                manifests.setdefault(m.name,m)
        for manifest in sorted(manifests.values(),key=lambda m:m.name):
            meta=json.loads(manifest.read_text());raw=manifest.with_name(manifest.name.replace('.manifest.json','.gz'))
            assert meta['family_id']==fid and 1<=meta['start']<=meta['end']<=10000
            assert hashlib.sha256(raw.read_bytes()).hexdigest()==meta['sha256'],str(raw)
            if not verify:
                chunk=set(range(meta['start'],meta['end']+1));assert not slots&chunk;slots|=chunk;c.update(meta['counts'])
                if meta['min_grade'] is not None:grade=min(meta['min_grade'],grade if grade is not None else 100.)
                continue
            local=Counter()
            with gzip.open(raw,'rt') as f:
                for line in f:
                    r=json.loads(line);slot=r['slot'];status=r['status'];assert r['family_id']==fid and meta['start']<=slot<=meta['end'] and slot not in slots
                    slots.add(slot);local[status]+=1
                    if status=='passed':
                        assert r['grade']>=95 and r['physical_checks'] and all(r['physical_checks'].values())
                        h=r['input_hash']
                        if h in seen:c['duplicate_across_chunks']+=1;continue
                        seen.add(h);grade=min(r['grade'],grade if grade is not None else 100.)
                    else:rejections[fid][status]+=1
                    c[status]+=1
            assert local==Counter(meta['counts'])
        counts.update(c);family[fid]=dict(attempted=len(slots),accepted=c['passed'],min_grade=grade,status_counts=dict(c),campaign_complete=len(slots)==10000)
    if not verify:
        # Use only the full aggregate's across-chunk distinct count if present;
        # manifest-only pass counts are a progress upper bound, not admission.
        completed=folder/'campaign_summary.json'
        if completed.exists():
            summary=json.loads(completed.read_text());counts=Counter(summary['counts'])
            for f,v in summary['families'].items():
                family[f]['accepted']=v['counts'].get('passed',0)
        else:counts['passed']=0
    return dict(batch=batch,admitted=len(expected),attempted=sum(x['attempted'] for x in family.values()),distinct_passed=counts['passed'],counts=dict(counts),complete=all(v['campaign_complete'] for v in family.values()),families=family)
def main():
    parser=argparse.ArgumentParser();parser.add_argument('--verify-records',action='store_true');args=parser.parse_args()
    admitted={fid:35 for fid in UPGRADES}
    for i in range(36,49):
        for f in json.loads((ROOT/f'upgrade{i:03d}'/'admissions.json').read_text()):
            assert f not in admitted,('repeated family',f,i);admitted[f]=i
    assert set(admitted)==cumulative_admissions()
    prior=json.loads((ROOT/'upgrade044'/'cumulative_summary.json').read_text());batches=[audit_batch(i,args.verify_records) for i in range(45,49)]
    total=prior['distinct_upgraded_passed']+sum(b['distinct_passed'] for b in batches);attempted=prior['attempted']+sum(b['attempted'] for b in batches)
    min_grade=min([prior['minimum_passing_grade']]+[f['min_grade'] for b in batches for f in b['families'].values() if f['min_grade'] is not None])
    gap=json.loads((ROOT/'competitor_gap_register033.json').read_text())['counts'];brd=list(csv.DictReader(open(ROOT/'brd_23_domain_trace033.csv')))
    pending=[];allrows=[]
    for row in catalog():
        fid=row['family_id'];x=dict(family_id=fid,label=row['name'],domain=row['domain'],scope=row['scope'],admitted=fid in admitted,admission_checkpoint=admitted.get(fid),candidate_status=row['candidate_status'])
        if fid not in admitted:pending.append(x)
        for b in batches:
            if fid in b['families']:x.update(b['families'][fid])
        allrows.append(x)
    assert len(allrows)==400 and len(pending)==400-len(admitted)
    report=dict(target_families=400,admitted_families=len(admitted),remaining_families=len(pending),target_configurations=4000000,attempted=attempted,distinct_upgraded_passed=total,remaining_configurations=4000000-total,minimum_passing_grade=min_grade,all_new_campaigns_complete=all(b['complete'] for b in batches),record_level_record_verification=args.verify_records,brd_scoped_verified=sum(r['Status']=='Scoped verified' for r in brd),brd_total=len(brd),competitor_register=gap,external_dependencies_closed_this_run=0,batches=[{k:v for k,v in b.items() if k!='families'} for b in batches],pending_by_candidate_status=dict(Counter(x['candidate_status'] for x in pending)),qualification='Bounded independent mathematical/reference cases; not industrial, foundry, aerospace, automotive, or vendor certification. Grades are internal metrics.')
    dump(OUT/'closure_audit.json',report);dump(OUT/'closure_family_register.json',allrows)
    keys=list(dict.fromkeys(k for r in allrows for k in r))
    with (OUT/'closure_family_register.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys);w.writeheader();w.writerows(allrows)
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
