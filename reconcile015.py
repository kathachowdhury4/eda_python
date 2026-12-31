"""Merge branch reference recipes without replacing a passing original or expansion."""
import collections,gzip,hashlib,json,pathlib,sys,zipfile
ROOT=pathlib.Path(__file__).resolve().parent
R=ROOT/'reports'
branch=pathlib.Path(sys.argv[1]); prior=pathlib.Path(sys.argv[2])
with zipfile.ZipFile(branch) as z:
    manifest=json.loads(z.read('eda_python/CHECKPOINT_SHA256.json'))
    assert all(hashlib.sha256(z.read('eda_python/'+k)).hexdigest()==h for k,h in manifest.items())
    for n in ('campaign013.py','campaign013_exclusions.py','campaign_scheduled010.py'):
        p=ROOT/'eda'/n; data=z.read('eda_python/eda/'+n)
        if p.exists():assert p.read_bytes()==data
        else:p.write_bytes(data)
    a={x['allocation_id']:x for x in map(json.loads,(R/'model_modules_012_evidence.jsonl').open()) if x.get('passed') is True}
    b={x['allocation_id']:x for x in map(json.loads,z.open('eda_python/reports/model_modules_013_evidence.jsonl')) if x.get('passed') is True}
assert len(a)==53405 and len(b)==54145 and a.keys()<=b.keys()
assert all(a[k]['input_hash']==b[k]['input_hash'] for k in a)
new={k:b[k] for k in b.keys()-a.keys()}; families={x['family_id'] for x in new.values()}
seen=collections.defaultdict(set)
for x in a.values():seen[x['family_id']].add(x['input_hash'])
repair=json.loads((ROOT/'data/family_grid_duplicate_repairs.json').read_text())
with zipfile.ZipFile(prior) as z:
    for fid in sorted(families):
        paths=[p for p in z.namelist() if p.endswith('/'+fid+'.jsonl.gz') and '/family_grid_attempt' in p]
        assert len(paths)==1,(fid,paths)
        for line in gzip.decompress(z.read(paths[0])).splitlines():
            x=json.loads(line);x=repair.get(x['id'],x);assert x.get('passed') is True
            seen[fid].add(x['input_hash'])
    for fid in families:
        p=R/'family_grid_resume015'/(fid+'.jsonl.gz')
        if p.exists():
            for x in map(json.loads,gzip.open(p,'rt')):
                if x.get('passed') is True:seen[fid].add(x['input_hash'])
allowed=[];collisions=[]
for k,x in sorted(new.items()):
    f=x['family_id'];h=x['input_hash']
    if h in seen[f]:collisions.append({'id':k,'family_id':f,'input_hash':h});continue
    seen[f].add(h);allowed.append(k)
records={x['model_allocation_id']:x for x in map(json.loads,(ROOT/'data/model_configuration_design_trace.jsonl').open()) if x['model_allocation_id'] in new}
slots=collections.defaultdict(list)
for k in allowed:
    r=records[k];slots[(r['family_id'],r['profile_id'])].append(r['configuration_slot'])
(ROOT/'eda/reconcile015_slots.py').write_text('"""Admissible, cross-catalogue distinct original profile slots."""\nALLOWED='+repr({k:tuple(v) for k,v in sorted(slots.items())})+'\n')
# Preserve the existing diode tightening, compact bundle extensions and grid APIs.
p=ROOT/'eda/campaign.py';s=p.read_text();marker='def structured_eligible(fid,pid,slot):'
addition='''from .campaign013 import register as register_reconciled013
from .reconcile015_slots import ALLOWED as ALLOWED_RECONCILED015
def case_reconciled015(fid,pid,fn,rtol,atol):
    key=(fid,pid)
    if key in ALLOWED_RECONCILED015 and key not in STRUCTURED and not (fid in CASES and pid in ("P02","P03","P04","P07","P10")):
        STRUCTURED[key]=(fn,rtol,atol)
        STRUCTURED_SLOTS[key]=frozenset(ALLOWED_RECONCILED015[key])
register_reconciled013(case_reconciled015)
'''
assert marker in s and addition not in s;p.write_text(s.replace(marker,addition+marker))
(R/'reconciliation015.json').write_text(json.dumps({'old_original_overlap':len(a),'same_id_input_conflicts':0,'branch_new':len(new),'expansion_input_collisions':collisions,'candidate_original_ids':allowed,'source_manifest_entries_verified':len(manifest)},indent=2))
print('allowed',len(allowed),'cross-catalogue collisions',len(collisions))
