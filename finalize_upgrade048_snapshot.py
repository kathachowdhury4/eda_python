"""Audit 048 completed chunks, using the verified 047 cumulative baseline."""
import json,gzip,hashlib,collections,re,shutil
from pathlib import Path
root=Path('reports');out=root/'upgrade048';prior=json.load(open(root/'upgrade047/cumulative_summary.json'))
admitted=json.load(open(out/'admissions.json'));status=collections.Counter();families={}
for f in admitted:
    m={}
    for src in (out/'campaign'/f,root/'upgrade048_parallel/campaign'/f):
        for p in src.glob('*.manifest.json'):m.setdefault(p.name,p)
    slots=set();seen=set();c=collections.Counter();min_grade=None
    for p in sorted(m.values()):
        a=json.load(open(p));data=p.with_name(p.name.replace('.manifest.json','.gz'));assert a['family_id']==f and hashlib.sha256(data.read_bytes()).hexdigest()==a['sha256'];local=collections.Counter()
        with gzip.open(data,'rt') as stream:
            for line in stream:
                x=json.loads(line);s=x['status'];assert x['slot'] not in slots and x['family_id']==f and a['start']<=x['slot']<=a['end'];slots.add(x['slot']);local[s]+=1
                if s=='passed':
                    assert x['grade']>=95 and x['physical_checks'] and all(x['physical_checks'].values())
                    h=x['input_hash']
                    if h in seen:c['duplicate_across_chunks']+=1;continue
                    seen.add(h);min_grade=min(x['grade'],min_grade if min_grade is not None else 100.)
                c[s]+=1
        assert local==collections.Counter(a['counts'])
    status.update(c);families[f]=dict(attempted=len(slots),counts=dict(c),min_grade=min_grade,complete=len(slots)==10000)
total=prior['distinct_upgraded_passed']+status['passed'];attempted=prior['attempted']+sum(status.values());d=dict(attempted=attempted,distinct_upgraded_passed=total,remaining=4000000-total,minimum_passing_grade=min(prior['minimum_passing_grade'],min([v['min_grade'] for v in families.values() if v['min_grade'] is not None],default=100.)),counts_this_batch=dict(status),batch_attempted=sum(status.values()),batch_target=90000,all_complete=all(v['complete'] for v in families.values()),families=families)
(out/'cumulative_summary.json').write_text(json.dumps(d,indent=2))
for n in (45,46,47,48):
    f=Path(f'/tmp/build0{n}.log')
    if f.exists():shutil.copyfile(f,root/f'upgrade0{n}'/'build.log')
for source,dest in [('/tmp/test045.log',root/'upgrade045'/'targeted_tests.log'),('/tmp/test046_048_targeted.log',out/'targeted_tests.log'),('/tmp/test048_full.log',out/'full_regression_snapshot.log'),('/tmp/validate048_multiphysics.log',out/'project_validation.log')]:
    if Path(source).exists():shutil.copyfile(source,dest)
s=Path('/tmp/test048_full.log').read_text();match=re.search(r'Ran (\d+) tests? in ([0-9.]+)s',s)
regression=dict(completed=bool(match),total=int(match.group(1)) if match else None,result=s.splitlines()[-1] if match else 'RUNNING',reported_progress=sum(len(v) for v in re.findall(r'(?m)^[.sEFx]+$',s)))
(out/'regression_snapshot.json').write_text(json.dumps(regression,indent=2))
report=f"""# EDA model upgrade checkpoint 048

Source written directly in workspace, with no ZIP packaging.

## Admission
- 206 previously admitted families; 105 new admissions in 045–048; 311 / 400 cumulative.
- 127 candidate implementations across four checkpoints, of which 105 met nominal/stress verification and material-improvement gate.
- 89 unresolved families: 53 without a candidate, 18 exact-core blocked, 18 implemented but not admitted.
- 254 candidate comparison cases; 253 passed their bounded candidate checks.

## Actual configuration evidence
- 4,000,000 immutable allocation target; {attempted:,} distinct allocation slots attempted.
- {total:,} distinct passing upgraded input hashes; {4_000_000-total:,} not accepted.
- Minimum accepted internal grade {d['minimum_passing_grade']:.8f}; not a certification score.
- Checkpoint 048: {d['batch_attempted']:,} / 90,000 allocations attempted; counts {dict(status)}.
- Cross-directory evidence deduplicated by family/slot and parameter hash; manifest SHA-256 checked.
- Complete 048 campaign: {d['all_complete']}.

## Regression
- 6 targeted checkpoint-045 tests passed; 19 targeted 046–048 tests passed.
- 11 nonuniform 3D and end-to-end project validation checks passed.
- Full regression snapshot: {regression}.

## Scope caveats
- 138/138 existing BRD requirements marked scoped verified and 970/1000 scoped competitor gaps closed in checkpoint 033; 30 external dependencies remain unchanged.
- Uniform affine thermoelastic is a patch solution; Taylor–Green is a periodic 2D manufactured flow with z-invariant geometry; scalar and synthetic ML cases do not constitute general multiphysics or measured industrial qualification.
- External exact compact releases, foundry decks, process and package DRC, and hardware correlation remain dependent on authorized sources and physical validation.
"""
Path('UPGRADE_CHECKPOINT_048.md').write_text(report)
print(json.dumps({k:v for k,v in d.items() if k!='families'},indent=2));print(regression)
