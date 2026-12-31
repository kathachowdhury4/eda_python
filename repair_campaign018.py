"""Repair only uncommitted new duplicate K-map cases; preserve rejected rows."""
import gzip,hashlib,json,os,pathlib,zipfile
from campaign017 import OUT,prior,read_commit
from resume_grid016 import audit
from eda.family_grid import configuration,validate,repairs,parse,strategy
from eda.catalog import hash_value
from eda.reference_quality import check_existing,grade_checks
def main(previous_archive):
    with zipfile.ZipFile(previous_archive) as z:old=json.loads(z.read('SHA256_MANIFEST.json'))
    fid='D05-F04';folder=OUT/fid
    if not folder.is_dir():return
    seen,slots=prior(fid); batches=[]
    for p in sorted(folder.glob('[0-9]*')):
        m=read_commit(p,fid,seen,slots);batches.append((p,m))
    history=[]
    for p,m in batches:
        if not m['counts'].get('failed'):continue
        key='eda_python/'+str(p.relative_to(OUT.parent.parent))+'/manifest.json'
        assert key not in old,'A prior saved commit cannot be rewritten'
        raw=(p/'cases.jsonl.gz').read_bytes();rows=list(map(json.loads,gzip.decompress(raw).splitlines()))
        delta=json.loads((p/'repairs.json').read_text())
        for i,row in enumerate(rows):
            if row.get('error')!='duplicate operative input; no verified alternate':continue
            aid=row['id'];_,slot=parse(aid);cfg=configuration(fid,slot);table=repairs();assert aid not in table
            # Use a separately reserved region of the 16-bit truth table space.
            for signature in range(20000+slot,65536):
                pp=strategy(fid,slot).parameters({'inputs':list('abcd'),'ones':[k for k in range(16) if signature>>k&1],'dont_cares':[]})
                h=hash_value(pp)
                if h in seen:continue
                entry={'parameters':pp,'expected':{'truth_signature':signature},'previous_duplicate_hash':cfg['input_hash'],'input_hash':h};table[aid]=entry
                try:
                    v=validate(fid,slot)
                    if v['passed'] is True and v['checks']['truth_signature']['actual']==signature and grade_checks(check_existing(v['checks']))>=95:
                        entry.update({k:v[k] for k in ('output_hash','checks','grade','passed')})
                        delta[aid]=entry;seen.add(h);rows[i]=v
                        history.append({'rejected':row,'replacement':v,'rejected_commit_sha256':m['sha256']});break
                except Exception:pass
                table.pop(aid,None)
        raw=gzip.compress(('\n'.join(json.dumps(x,separators=(',',':'),allow_nan=False) for x in rows)+'\n').encode(),compresslevel=3,mtime=0)
        d=json.dumps(delta,separators=(',',':'),allow_nan=False).encode()
        c,g=audit(fid,raw,set(),set())
        m.update(counts=c,minimum_grade=g,repairs=len(delta),sha256=hashlib.sha256(raw).hexdigest(),repair_sha256=hashlib.sha256(d).hexdigest())
        for name,data in [('cases.jsonl.gz',raw),('repairs.json',d),('manifest.json',json.dumps(m,indent=2).encode())]:
            tmp=p/('.'+name+'.tmp');tmp.write_bytes(data);os.replace(tmp,p/name)
    (OUT.parent/'campaign018_repair_history.json').write_text(json.dumps(history,indent=2))
    print('repaired K-map rows',len(history),flush=True)
if __name__=='__main__':
    import sys
    main(sys.argv[1])
