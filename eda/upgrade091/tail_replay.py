"""Selected-family replay with verified archive identity and family-only masks.
The prior global ledgers are previously verified; here we validate exact
per-family records before replaying requested canonical ranges. Final global
merge verifies all prior IDs and de-duplicates identical lane overlap.
"""
from typing import Any as _EDAAny
from eda.observability import instrument as _eda_instrument
import argparse,concurrent.futures,gzip,hashlib,json
from pathlib import Path
from ..spec import require
from ..upgrade090.replay import canonical_counts,jobs_for,run_range
from ..upgrade087.replay import read_chunk,aggregate

def masks_for(pairs: '_EDAAny',families: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    masks={f:bytearray(10001) for f in families};prefix={('"family":"'+f+'"').encode():f for f in families}
    for records,summary in pairs:
        p=Path(records);m=json.loads(Path(summary).read_text());require(hashlib.sha256(p.read_bytes()).hexdigest()==m['fresh_records_sha256'],"Prior archive identity")
        counts=dict.fromkeys(families,0)
        with gzip.open(p,'rb') as stream:
            for line in stream:
                # Archived rows always use the compact family-leading encoding.
                for key,f in prefix.items():
                    if key not in line:continue
                    row=json.loads(line);i=row['slot'];require(row['family']==f and 1<=i<=10000 and not masks[f][i] and row['status']=='passed' and row['grade']>=95,"Prior family record")
                    masks[f][i]=1;counts[f]+=1;break
        require(all(n==m['families'].get(f,{}).get('attempted',0) for f,n in counts.items()),"Prior family count")
    return masks

@_eda_instrument("upgrade091.tail_replay.execute")
def execute(root: '_EDAAny',pairs: '_EDAAny',start: '_EDAAny',end: '_EDAAny',workers: 'int'=3,seconds: 'int'=0,block: 'int'=1250,skip_roots: 'tuple[_EDAAny, ...]'=()) -> '_EDAAny':
    root=Path(root);root.mkdir(parents=True,exist_ok=True);versions,counts=canonical_counts();versions={f:v for f,v in versions.items() if start<=f<=end};require(bool(versions),"Selected family range")
    masks=masks_for(pairs,versions)
    for other in skip_roots:
        for f in versions:
            for p in sorted((Path(other)/f).glob('*.json')):
                _,rows=read_chunk(p)
                for r in rows:
                    i=r['slot'];require(1<=i<=10000 and r['status']=='passed' and r['grade']>=95,"Skip chunk failed qualification")
                    masks[f][i]=1
    planned={f:bytearray(m) for f,m in masks.items()}
    for folder in root.glob('D??-F??'):
        require(folder.name in planned,"Existing family outside selection")
        for p in folder.glob('*.json'):
            _,rows=read_chunk(p)
            for r in rows:
                i=r['slot'];require(1<=i<=10000 and not planned[folder.name][i],"Prior/chunk overlap");planned[folder.name][i]=1
    jobs=jobs_for(versions,counts,planned,root,seconds,block,prior_masks=masks)
    print(json.dumps(dict(stage='planned',families=list(versions),jobs=len(jobs),remaining=sum(counts[f]-sum(planned[f]) for f in versions))),flush=True)
    with concurrent.futures.ProcessPoolExecutor(max_workers=workers) as pool:
        for future in concurrent.futures.as_completed([pool.submit(run_range,j) for j in jobs]):
            print(json.dumps(future.result()),flush=True)
    result=aggregate(root);print(json.dumps({k:v for k,v in result.items() if k!='families'}),flush=True);return result
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('root');p.add_argument('--prior',nargs=2,action='append',required=True);p.add_argument('--start',required=True);p.add_argument('--end',required=True);p.add_argument('--workers',type=int,default=3);p.add_argument('--seconds',type=int,default=0);p.add_argument('--block',type=int,default=1250);p.add_argument('--skip-root',action='append',default=[]);a=p.parse_args();execute(a.root,a.prior,a.start,a.end,a.workers,a.seconds,a.block,a.skip_root)
