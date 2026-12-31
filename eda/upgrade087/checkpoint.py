"""Portable fresh-record checkpoint, not a ZIP file. Deduplicates concurrent
lanes by exact allocation ID and rejects inconsistent results; restore
materializes original 250-row chunks so the full replay can resume."""
from typing import Any as _EDAAny
import collections,gzip,hashlib,json,os
from pathlib import Path
from .replay import read_chunk,store,TARGET
from ..spec import require

def combine(roots: '_EDAAny',dest: '_EDAAny') -> 'dict[_EDAAny, _EDAAny]':
    roots=[Path(x) for x in roots];dest=Path(dest);dest.parent.mkdir(parents=True,exist_ok=True)
    counts=collections.Counter();families={};minimum=None;differences=0;duplicate=0
    tmp=dest.with_suffix('.tmp')
    with gzip.open(tmp,'wt',compresslevel=3) as out:
        for fid in sorted({p.name for root in roots for p in root.glob('D??-F??')}):
            accepted={}
            for root in roots:
                for file in sorted((root/fid).glob('*.json')):
                    _,rows=read_chunk(file)
                    for r in rows:
                        key=r['slot']
                        if key in accepted:
                            require(accepted[key]==r,"Conflicting duplicate replay record")
                            duplicate+=1
                        else:accepted[key]=r
            C=collections.Counter();grades=[];diff=0
            for slot,r in sorted(accepted.items()):
                out.write(json.dumps(dict(family=fid,**r),separators=(',',':'),allow_nan=False)+'\n')
                C[r['status']]+=1;diff+=r.get('digest_match') is False
                if r['status']=='passed':require(r['grade']>=95,"Fresh grade gate");grades.append(r['grade'])
            if accepted:
                mn=min(grades,default=None);families[fid]=dict(attempted=len(accepted),passed=C['passed'],minimum_grade=mn,digest_mismatches=diff,counts=dict(C));counts.update(C);differences+=diff
                if mn is not None:minimum=mn if minimum is None else min(minimum,mn)
    os.replace(tmp,dest);n=sum(counts.values());require(n<=TARGET,"Historical model limit")
    report=dict(target=TARGET,attempted=n,passed=counts['passed'],not_attempted=TARGET-n,remaining_not_passing=TARGET-counts['passed'],minimum_grade=minimum,counts=dict(counts),digest_mismatches=differences,duplicate_executions_excluded=duplicate,families_with_execution=len(families),fresh_records_sha256=hashlib.sha256(dest.read_bytes()).hexdigest(),families=families,scope='Actual fresh historical replay, only completed unique allocation IDs; numerical internal reference contract')
    return report

def restore(source: '_EDAAny',root: '_EDAAny') -> None:
    root=Path(root);require(not root.exists() or not list(root.glob('D??-F??')),"Restore requires clean replay root")
    root.mkdir(parents=True,exist_ok=True);fid=None;buf=[];seen=set()
    def flush() -> None:
        if buf:
            folder=root/fid;folder.mkdir(exist_ok=True);store(folder,buf)
    with gzip.open(source,'rt') as f:
        for line in f:
            row=json.loads(line);new=row.pop('family')
            if new!=fid:
                flush();buf=[];fid=new;require(fid not in seen,"Family order/repetition");seen.add(fid)
            require(not buf or row['slot']>buf[-1]['slot'],"Slot ordering")
            buf.append(row)
            if len(buf)==250:flush();buf=[]
        flush()
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();sub=p.add_subparsers(dest='command',required=True)
    a=sub.add_parser('combine');a.add_argument('destination');a.add_argument('roots',nargs='+');a.add_argument('--summary',required=True)
    a=sub.add_parser('restore');a.add_argument('source');a.add_argument('root');a=p.parse_args()
    if a.command=='combine':
        r=combine(a.roots,a.destination);Path(a.summary).write_text(json.dumps(r,indent=2));print(json.dumps({k:v for k,v in r.items() if k!='families'}))
    else:restore(a.source,a.root)
