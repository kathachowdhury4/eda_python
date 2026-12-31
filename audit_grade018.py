"""Re-grade actual historical raw checks at the 95 floor, preserving old evidence."""
import collections,gzip,hashlib,json,math,pathlib,sys,zipfile
from eda.reference_quality import check_existing,grade_checks,MIN_REFERENCE_GRADE
from eda.family_grid import repairs,parse
from resume_grid015 import R
BASE=R.parent
def empty():
    return {'checked':0,'graded':0,'exact_or_zero':0,'passed95':0,'below95_or_invalid':0,'minimum_grade':None}
def count(row,label,fid,aid,stats,detail,bad):
    checks=row.get('checks')
    if row.get('passed') is not True or not checks:
        raise ValueError(f'Cannot regrade absent accepted raw evidence {label} {aid}')
    c=check_existing(checks);grade=grade_checks(c)
    for s in (stats[label],detail[fid]):
        s['checked']+=1
        s['graded' if grade is not None else 'exact_or_zero']+=1
        good=all(q['passed'] for q in c.values())
        s['passed95' if good else 'below95_or_invalid']+=1
        if grade is not None:s['minimum_grade']=grade if s['minimum_grade'] is None else min(grade,s['minimum_grade'])
    if not good:bad.append({'checkpoint':label,'allocation_id':aid,'family_id':fid,'grade':grade,'checks':c})
def historical_zip(path,label,stats,detail,bad):
    with zipfile.ZipFile(path) as z:
        manifest=json.loads(z.read('SHA256_MANIFEST.json'))
        if label=='013':
            names=[n for n in manifest if '/family_grid_attempt' in n and n.endswith('.jsonl.gz')]
            diode={x['id']:x for x in map(json.loads,(R/'diode_sweep_revalidation.jsonl').open()) if x.get('id','').startswith('EDA4-')}
            assert len(diode)==9800
            patches=repairs()
        elif label=='014':names=[n for n in manifest if '/family_grid_extended014/' in n and n.endswith('.jsonl.gz')]
        elif label=='015':names=[n for n in manifest if '/family_grid_resume015/' in n and n.endswith('.jsonl.gz')]
        else:names=[n for n in manifest if n.endswith('.jsonl.gz') and ('/family_grid_resume016/' in n or '/family_grid_campaign017/' in n)]
        for name in sorted(names):
            raw=z.read(name);assert hashlib.sha256(raw).hexdigest()==manifest[name],name
            actual_label=label
            if label=='016_017':actual_label='016' if '/family_grid_resume016/' in name else '017'
            for line in gzip.decompress(raw).splitlines():
                row=json.loads(line);aid=row['id'];fid,slot=parse(aid)
                if label=='013':
                    if fid=='D04-F10':
                        row2=diode[aid];assert row2['input_hash']==row['input_hash'];row=row2
                    elif row.get('passed') is not True:
                        row2=patches[aid];assert row2['previous_duplicate_hash']==row['input_hash'];row=row2
                count(row,actual_label,fid,aid,stats,detail,bad)
        print('read',label,len(names),flush=True)
def main():
    stats=collections.defaultdict(empty);detail=collections.defaultdict(empty);bad=[]
    for name,label in [('model_modules_012_evidence.jsonl','012_original'),('original_reconciliation015.jsonl','015_original')]:
        with (R/name).open() as f:
            for row in map(json.loads,f):
                if row.get('passed') is True:count(row,label,row['family_id'],row['allocation_id'],stats,detail,bad)
    for p,label in zip(sys.argv[1:],('013','014','015','016_017')):
        historical_zip(p,label,stats,detail,bad)
    expected={'012_original':53405,'015_original':740,'013':2737868,'014':58800,'015':67900,'016':96000,'017':449082}
    assert {k:v['checked'] for k,v in stats.items()}==expected,stats
    out={'minimum_grade_required':MIN_REFERENCE_GRADE,'prior_evidence_count':sum(expected.values()),'prior_cases_at_95_or_exact':sum(v['passed95'] for v in stats.values()),'prior_cases_requiring_remediation':len(bad),'minimum_numeric_grade':min(v['minimum_grade'] for v in stats.values() if v['minimum_grade'] is not None),'by_checkpoint':stats,'by_family':detail,'below95':bad,'qualification':'scoped reference agreement only'}
    (R/'grade95_historical018.json').write_text(json.dumps(out,indent=2))
    print(json.dumps({k:v for k,v in out.items() if k not in ('by_family','below95')},indent=2),flush=True)
if __name__=='__main__':main()
