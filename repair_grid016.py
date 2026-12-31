"""Repair only rejected new IDs using changed operative inputs and analytic expectations."""
import copy, gzip, hashlib, json, math, os
from resume_grid016 import OUT, audit, load_prior
from repair_family_grid_wave3 import alternatives
from eda.family_grid import configuration, repairs, strategy, validate, parse
from eda.catalog import DATA, hash_value

def candidates(fid,p,e):
    yield from alternatives(fid,p,e)
    for k in range(1,201):
        q=copy.deepcopy(p);r=copy.deepcopy(e)
        if fid in ('D08-F11','D10-F07'):
            q['rows']+=k
            q['nets'][0][1][0]=q['rows']-1
            q['nets'][1][1][0]=q['rows']-1
            q['capacity']=2 # two disjoint straight paths: zero overflow
        elif fid=='D05-F04':
            # Reserve high 16-bit truth words outside the 117..9916 base grid.
            signature=20000+int(r['truth_signature'])+k
            q['ones']=[bit for bit in range(16) if signature>>bit&1]
            r['truth_signature']=signature
        elif fid=='D19-F08':
            q['learning_rate']=.25+k*.0001
            r['train_rmse']=(1-q['learning_rate'])**q['trees']
        elif fid=='D16-F18':
            q['chains']+=k+100
            r['max_length']=math.ceil(len(q['flops'])/q['chains'])
            r['min_length']=len(q['flops'])//q['chains']
        else:return
        yield q,r

def main():
    path=DATA/'family_grid_duplicate_repairs.json'; table=repairs(); before=set(table); hp=OUT/'repair_history.json'; history=json.loads(hp.read_text()) if hp.exists() else []; initial=len(history)
    for manifest in sorted(OUT.glob('D??-F??.json')):
        m=json.loads(manifest.read_text()); fid=m['family_id']; f=OUT/(fid+'.jsonl.gz')
        raw=f.read_bytes(); assert hashlib.sha256(raw).hexdigest()==m['sha256']
        rows=list(map(json.loads,gzip.decompress(raw).splitlines()))
        if not any(x.get('error')=='ValueError: duplicate operative input' for x in rows): continue
        seen,slots=load_prior(fid)
        audit(fid,raw,set(seen),set(slots))
        seen.update(x['input_hash'] for x in rows if x.get('passed') is True)
        for idx,x in enumerate(rows):
            if x.get('error')!='ValueError: duplicate operative input': continue
            _,slot=parse(x['id']); cfg=configuration(fid,slot); aid=x['id']; assert aid not in table
            for pp,ee in candidates(fid,cfg['parameters'],cfg['expected']):
                try:
                    pp=strategy(fid,slot).parameters(pp); h=hash_value(pp)
                    if h in seen: continue
                    table[aid]={'parameters':pp,'expected':ee,'previous_duplicate_hash':cfg['input_hash'],'input_hash':h}
                    v=validate(fid,slot)
                    if v.get('passed') is True and v['input_hash']==h:
                        table[aid].update({k:v[k] for k in ('output_hash','checks','grade','passed')})
                        seen.add(h); rows[idx]=v;history.append({'id':aid,'old_hash':cfg['input_hash'],'new_hash':h})
                        break
                    del table[aid]
                except Exception:
                    table.pop(aid,None)
        raw=gzip.compress(('\n'.join(json.dumps(x,separators=(',',':'),allow_nan=False) for x in rows)+'\n').encode(),compresslevel=3,mtime=0)
        seen,slots=load_prior(fid);counts,minimum=audit(fid,raw,seen,slots)
        m.update(counts=counts,minimum_grade=minimum,sha256=hashlib.sha256(raw).hexdigest())
        f.write_bytes(raw);manifest.write_text(json.dumps(m,indent=2))
    assert before<=set(table)
    path.write_text(json.dumps(table,separators=(',',':')))
    (OUT/'repair_history.json').write_text(json.dumps(history,indent=2))
    print('repaired',len(history)-initial,'cumulative',len(history))
if __name__=='__main__':main()
